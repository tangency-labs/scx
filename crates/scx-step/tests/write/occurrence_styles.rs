// Written for solidcorex. Apache-2.0.
//! #722: a plate is blue everywhere except at one end of one path.

use super::*;
use scx_num::math::Affine;
use scx_step::presentation::{Presentation, Style};
use scx_step::write::{OccurrenceStyle, StyleFault, plan};
use scx_testkit::bodies::made::{Hole, plate};

const BLUE: [f64; 3] = [0.0, 0.0, 1.0];
const RED: [f64; 3] = [1.0, 0.0, 0.0];
const OVERRIDE: &str = "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM";

fn pair<'a>(body: &'a Brep, blue: &'a Colour) -> [Part<'a>; 3] {
    let child = |i, name, x| Child {
        name,
        ..Child::new(i, at([x, 0.0, 0.0]))
    };
    [
        Part {
            name: "Two pairs",
            children: vec![child(1, "Left", 0.0), child(1, "Right", 200.0)],
            ..Part::default()
        },
        Part {
            name: "Pair",
            children: vec![child(2, "A", 0.0), child(2, "B", 80.0)],
            ..Part::default()
        },
        Part {
            name: "Plate",
            bodies: vec![Body {
                colour: Some(blue),
                ..Body::new("plate", body)
            }],
            ..Part::default()
        },
    ]
}

fn red(path: &[usize]) -> OccurrenceStyle {
    OccurrenceStyle {
        path: path.to_vec(),
        body: 0,
        face: None,
        colour: Some(Colour::new(RED, 0.25, "Signal").unwrap()),
        hidden: false,
    }
}

fn save(parts: &[Part<'_>], root: usize, opts: &WriteOptions) -> String {
    let file = run(|cx| write(parts, root, opts, cx)).unwrap();
    assert!(file.omitted.is_empty(), "{:?}", file.omitted);
    file.into_parts().0.text
}

/// Move the definition's styled item past the override, including every reference to it.
fn base_last(text: &str, ex: &Exchange) -> String {
    let id = |kind| ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
    let base = id("STYLED_ITEM");
    assert!(base < id(OVERRIDE));
    let old = base.to_string();
    let new = (ex.last_id().unwrap() + 1).to_string();
    let mut fields = text.split('#');
    let mut out = fields.next().unwrap().to_owned();
    for field in fields {
        let n = field.bytes().take_while(u8::is_ascii_digit).count();
        let (number, rest) = field.split_at(n);
        out.push('#');
        out.push_str(if number == old { &new } else { number });
        out.push_str(rest);
    }
    out
}

/// The sequence of usages of a body, from the product tree alone.
fn path(tree: &scx_step::ProductTree, mut index: usize) -> Vec<u64> {
    let mut ids = Vec::new();
    while let Some(parent) = tree.instances[index].parent {
        ids.push(tree.instances[index].by.as_ref().unwrap().entity);
        index = parent;
    }
    ids.reverse();
    ids
}

#[test]
fn only_the_selected_b_is_red_in_either_record_order() {
    let hole = Hole {
        centre: [15.0, 10.0],
        radius: 3.0,
    };
    let body = plate(&at([0.0; 3]), [30.0, 20.0], mm(10.0), &[hole], &doc())
        .unwrap()
        .body;
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    for (root, selected, x) in [(1, vec![1], 80.0), (0, vec![1, 1], 280.0)] {
        let mut opts = WriteOptions::default().without_validation();
        opts.occurrence_styles.push(red(&selected));
        let text = save(&parts, root, &opts);
        let (ex, imported) = read_back(&text);
        let tree = &imported.read.products;
        assert_eq!(imported.built.len(), 1);
        let built = &imported.built[0];
        let item = built.entity;
        let (volume, area, moments) = measure(&built.body);
        close(volume, 6000.0 - 90.0 * PI, 1e-9);
        close(area, 2200.0 + 42.0 * PI, 1e-9);
        for (m, centre) in moments.into_iter().zip([15.0, 10.0, 5.0]) {
            close(m / volume, centre, 1e-9);
        }
        let look = presentation(&ex);
        let reordered = parse(&base_last(&text, &ex)).unwrap().exchange;
        assert_eq!(presentation(&reordered), look);
        assert!(look.unresolved.is_empty());
        assert_eq!(look.styles.len(), 1);
        assert_eq!(look.styles[&item].colour, BLUE);
        assert_eq!(look.occurrences.len(), 1);
        assert_eq!(tree.placed.len(), if root == 1 { 2 } else { 4 });
        let mut chosen = None;
        for placement in &tree.placed {
            assert_eq!(placement.body, item);
            let here = path(tree, placement.instance);
            let origin = placement.world.placed().unwrap().apply(Point3::ORIGIN);
            let own = origin.x == x;
            let resolved = look.style_at(&here, item).unwrap();
            assert_eq!(resolved.colour, if own { RED } else { BLUE });
            assert!(!look.hidden_at(&here, item));
            if own {
                assert!(chosen.replace(here.clone()).is_none());
                assert_eq!(look.occurrences[&here].len(), 1);
                assert_eq!(
                    look.occurrences[&here][&item].style.as_ref(),
                    Some(resolved)
                );
                assert_eq!(resolved.name.as_deref(), Some("Signal"));
                assert_eq!(resolved.opacity, Some(0.25));
            }
        }
        let here = chosen.unwrap();
        let own = &look.occurrences[&here][&item];
        let style = own.style.as_ref().unwrap();
        let mut again = WriteOptions::default().without_validation();
        again.occurrence_styles.push(OccurrenceStyle {
            path: selected,
            body: 0,
            face: None,
            hidden: own.hidden,
            colour: Some(
                Colour::new(
                    style.colour,
                    style.opacity.unwrap(),
                    style.name.as_ref().unwrap(),
                )
                .unwrap(),
            ),
        });
        let (saved, _) = read_back(&save(&parts, root, &again));
        assert_eq!(presentation(&saved), look);
        again.occurrence_styles.clear();
        let (cleared, _) = read_back(&save(&parts, root, &again));
        let inherited = presentation(&cleared);
        assert!(inherited.occurrences.is_empty());
        assert_eq!(inherited.style_at(&here, item).unwrap().colour, BLUE);
    }
}

/// Find A and B by name and check both the resolved colour and where it came from.
fn checked_uses(imported: &Import, b_x: f64, painted: bool) -> [(Frame, &Style); 2] {
    let tree = &imported.read.products;
    let look = &imported.presentation;
    let [built] = imported.built.as_slice() else {
        panic!("expected one shared plate")
    };
    let item = built.entity;
    assert_eq!(tree.parts.len(), 2);
    let plate = tree.parts.iter().position(|p| p.name == "Plate").unwrap();
    assert_eq!(tree.instances.len(), 3);
    assert_eq!(tree.placed.len(), 2);
    assert!(look.unresolved.is_empty());
    assert_eq!(look.styles.len(), 1);
    let base = &look.styles[&item];
    assert_eq!(base.colour, BLUE);
    assert_eq!(base.opacity, None);
    assert_eq!(base.name, None);
    assert_eq!(look.occurrences.len(), usize::from(painted));

    [("A", 0.0), ("B", b_x)].map(|(name, expected)| {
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
        assert_eq!(tree.instances[placed.instance].part, plate);
        assert_eq!(tree.shapes[placed.shape].part, plate);
        assert_eq!(placed.body, item);
        let world = placed.world.placed().unwrap();
        assert_eq!(
            *world,
            Affine::translation(Vec3::new(expected, 0.0, 0.0)),
            "{name}"
        );
        let here = path(tree, placed.instance);
        let resolved = look.style_at(&here, item).unwrap();
        assert!(!look.hidden_at(&here, item));
        if name == "B" && painted {
            let own = &look.occurrences[&here];
            assert_eq!(own.len(), 1);
            assert_eq!(own[&item].style.as_ref(), Some(resolved));
            assert_eq!(resolved.colour, RED);
            assert_eq!(resolved.name.as_deref(), Some("Signal"));
            assert_eq!(resolved.opacity, Some(0.25));
        } else {
            assert!(!look.occurrences.contains_key(&here), "{name}");
            assert_eq!(resolved, base, "{name}");
        }
        let frame =
            Frame::from_axes(world.apply(Point3::ORIGIN), world.x_axis(), world.z_axis()).unwrap();
        (frame, resolved)
    })
}

/// #935: carry the imported plate, placements and colours through each edit.
#[test]
fn moving_b_keeps_its_red_override_until_it_is_removed() {
    enum Edit {
        Paint,
        Move,
        Clear,
    }

    let hole = Hole {
        centre: [15.0, 10.0],
        radius: 4.0,
    };
    let body = plate(&at([0.0; 3]), [30.0, 20.0], mm(5.0), &[hole], &doc())
        .unwrap()
        .body;
    let blue = Colour::opaque(BLUE).unwrap();
    let options = WriteOptions::default().without_validation();
    let mut text = save(&pair(&body, &blue), 1, &options);

    for (x, painted, next) in [
        (80.0, false, Some(Edit::Paint)),
        (80.0, true, Some(Edit::Move)),
        (85.0, true, Some(Edit::Clear)),
        (85.0, false, None),
    ] {
        let (ex, imported) = read_back(&text);
        // A stale override must not survive in the file even if the reader ignores it.
        let overrides = ex.instances().filter(|(_, e)| e.name() == OVERRIDE);
        assert_eq!(overrides.count(), usize::from(painted));
        let [(a, base), (b, style)] = checked_uses(&imported, x, painted);
        let Some(next) = next else { break };
        let colour = Colour::opaque(base.colour).unwrap();
        let mut parts = pair(&imported.built[0].body, &colour);
        let children = &mut parts[1].children;
        children[0].placement = a;
        children[1].placement = b;
        let mut opts = WriteOptions::default().without_validation();
        match next {
            Edit::Paint => opts.occurrence_styles.push(red(&[1])),
            Edit::Move => {
                let shift = Affine::translation(Vec3::new(5.0, 0.0, 0.0));
                children[1].placement = b.transformed(&shift).unwrap().0;
                // Write B first so an override tied to the old index would colour A.
                children.reverse();
                let paint = Colour::new(
                    style.colour,
                    style.opacity.unwrap(),
                    style.name.as_ref().unwrap(),
                )
                .unwrap();
                opts.occurrence_styles.push(OccurrenceStyle {
                    path: vec![0],
                    body: 0,
                    face: None,
                    colour: Some(paint),
                    hidden: false,
                });
            }
            Edit::Clear => {} // Leave out B's override. Both uses inherit the plate's blue.
        }
        text = save(&parts, 1, &opts);
    }
}

#[test]
fn hiding_a_placement_and_making_a_face_transparent_are_independent() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let face = body.faces().next().unwrap().id();
    let mut opts = WriteOptions::default().without_validation();
    opts.occurrence_styles = vec![
        OccurrenceStyle {
            hidden: true,
            colour: None,
            ..red(&[1])
        },
        OccurrenceStyle {
            face: Some(face),
            colour: Some(Colour::new(RED, 0.0, "").unwrap()),
            ..red(&[1])
        },
    ];
    let w = run(|cx| write(&parts, 1, &opts, cx)).unwrap();
    assert!(w.omitted.is_empty());
    let f = w.faces[2][0].iter().find(|(k, _)| *k == face).unwrap().1;
    let (ex, imp) = read_back(&w.into_parts().0.text);
    let tree = &imp.read.products;
    let look = presentation(&ex);
    assert!(look.unresolved.is_empty());
    assert!(look.invisible.is_empty());
    let item = imp.built[0].entity;
    for placement in &tree.placed {
        let here = path(tree, placement.instance);
        let b = placement.world.placed().unwrap().apply(Point3::ORIGIN).x == 80.0;
        assert_eq!(look.hidden_at(&here, item), b);
        assert_eq!(look.style_at(&here, item).unwrap().colour, BLUE);
        assert!(!look.hidden_at(&here, f));
        assert_eq!(
            look.style_at(&here, f).and_then(|s| s.opacity),
            b.then_some(0.0)
        );
    }
}

#[test]
fn a_missing_or_ambiguous_path_never_recolours_the_definition() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let mut opts = WriteOptions::default().without_validation();
    opts.occurrence_styles.push(red(&[1, 1]));
    let text = save(&parts, 0, &opts);
    let ex = parse(&text).unwrap().exchange;
    let (id, e) = ex.instances().find(|(_, e)| e.name() == OVERRIDE).unwrap();
    let steps = e.params()[4].as_list().unwrap();
    let (a, b) = (steps[0].as_ref_id().unwrap(), steps[1].as_ref_id().unwrap());
    // B alone is ambiguous: both copies of the pair use that very same relationship.
    let short = text.replace(&format!("(#{a},#{b})"), &format!("(#{b})"));
    let look = presentation(&parse(&short).unwrap().exchange);
    assert_eq!(look.unresolved[&id], [b]);
    assert!(look.occurrences.is_empty());
    assert_eq!(look.styles, presentation(&ex).styles);

    opts.occurrence_styles = vec![
        red(&[1, 2]),
        red(&[1, 1]),
        red(&[1, 1]),
        OccurrenceStyle {
            body: 3,
            ..red(&[1, 0])
        },
        OccurrenceStyle {
            colour: None,
            ..red(&[0, 0])
        },
    ];
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);
    let causes = [
        StyleFault::Path,
        StyleFault::Conflict,
        StyleFault::Conflict,
        StyleFault::Target,
        StyleFault::Empty,
    ];
    assert_eq!(w.omitted.len(), causes.len());
    for (at, (_, o)) in w.omitted.iter().enumerate() {
        let cause = causes[at];
        assert_eq!(
            *o,
            Omitted::OccurrenceStyle {
                at,
                path: opts.occurrence_styles[at].path.clone(),
                cause
            }
        );
    }
    let look = presentation(&w.into_parts().0.exchange);
    assert!(look.occurrences.is_empty());
    assert_eq!(look.styles.values().next().unwrap().colour, BLUE);
    let err = run(|cx| write(&parts, 0, &opts.refusing_unwritable(), cx)).unwrap_err();
    assert!(
        matches!(err, WriteError::OccurrenceStyle { at: 0, path, cause: StyleFault::Path } if path == [1, 2])
    );
}

/// A second DATA section can give the same base style different visibility in two
/// places. A list that cannot be resolved in full must not partly hide the plate.
#[test]
fn an_invisibility_has_to_name_items_on_its_own_path() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let opts = WriteOptions::default()
        .without_validation()
        .with_occurrence_styles([red(&[1])]);
    let (mut ex, imp) = read_back(&save(&parts, 1, &opts));
    let tree = &imp.read.products;
    let item = imp.built[0].entity;
    let a = path(tree, tree.placed[0].instance);
    let b = path(tree, tree.placed[1].instance);
    let (over, e) = ex.instances().find(|(_, e)| e.name() == OVERRIDE).unwrap();
    let base = e.params()[3].as_ref_id().unwrap();
    let hide = |ids: &[u64], context| {
        Instance::simple(
            "CONTEXT_DEPENDENT_INVISIBILITY",
            vec![
                Param::List(ids.iter().copied().map(Param::Ref).collect()),
                Param::Ref(context),
            ],
        )
    };
    let id = ex.last_id().unwrap() + 1;
    let records = vec![
        (id, hide(&[base, over], a[0])),
        (id + 1, hide(&[over], b[0])),
    ];
    ex.sections.push(scx_p21::DataSection::new(None, records).0);
    let look = presentation(&ex);
    assert_eq!(look.unresolved.len(), 1);
    assert_eq!(look.unresolved[&id], a);
    assert!(!look.hidden_at(&a, item));
    assert!(look.hidden_at(&b, item));
    assert_eq!(look.style_at(&b, item).unwrap().opacity, Some(0.25));
    assert!(look.invisible.is_empty());
}

/// Each placement's x, colour and visibility, by x.
fn looks(ex: &Exchange) -> Vec<(f64, Option<[f64; 3]>, bool)> {
    let imp = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    let tree = &imp.read.products;
    let look = presentation(ex);
    let mut out: Vec<_> = tree
        .placed
        .iter()
        .map(|p| {
            let here = path(tree, p.instance);
            let x = p.world.placed().unwrap().apply(Point3::ORIGIN).x;
            let colour = look.style_at(&here, p.body).map(|s| s.colour);
            (x, colour, look.hidden_at(&here, p.body))
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// The text with `records` first in its data section.
fn with_records(text: &str, records: &str) -> Exchange {
    parse(&text.replacen("DATA;", &format!("DATA;\n{records}"), 1))
        .unwrap()
        .exchange
}

/// The block's layer is hidden. Painting B says nothing of whether B is seen, so both
/// placements stay hidden, as they are with nothing painted.
#[test]
fn painting_a_placement_of_a_hidden_part_does_not_show_it() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let file = |styles: Vec<OccurrenceStyle>, hide: bool| {
        let opts = WriteOptions::default()
            .without_validation()
            .with_occurrence_styles(styles);
        let text = save(&parts, 1, &opts);
        let ex = parse(&text).unwrap().exchange;
        let kind = "MANIFOLD_SOLID_BREP";
        let item = ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
        let records = format!(
            "#9001=PRESENTATION_LAYER_ASSIGNMENT('Hidden parts','',(#{item}));\n\
             #9002=INVISIBILITY((#9001));\n"
        );
        with_records(&text, if hide { &records } else { "" })
    };
    // The controls: nothing painted, and B hidden by its own record alone.
    assert_eq!(
        looks(&file(vec![], true)),
        [(0.0, Some(BLUE), true), (80.0, Some(BLUE), true)]
    );
    let own = OccurrenceStyle {
        hidden: true,
        ..red(&[1])
    };
    assert_eq!(
        looks(&file(vec![own], false)),
        [(0.0, Some(BLUE), false), (80.0, Some(RED), true)]
    );
    assert_eq!(
        looks(&file(vec![red(&[1])], true)),
        [(0.0, Some(BLUE), true), (80.0, Some(RED), true)]
    );
}

/// A `PRESENTATION_STYLE_BY_CONTEXT` whose context is the representation holding the block,
/// or the presentation listing its styled item, names no placement: it is the block's own
/// colour. One whose context is a placement stays with that placement.
#[test]
fn a_style_in_the_parts_own_context_is_the_parts_own() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let all = |kind: &str| -> Vec<u64> {
        let of = ex.instances().filter(|(_, e)| e.name() == kind);
        of.map(|(id, _)| id).collect()
    };
    let item = all("MANIFOLD_SOLID_BREP")[0];
    // The control: red in the context of the second placement.
    let b = all("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")[1];
    let records = format!(
        "#9001=DRAUGHTING_PRE_DEFINED_COLOUR('red');\n\
         #9002=FILL_AREA_STYLE_COLOUR('',#9001);\n\
         #9003=FILL_AREA_STYLE('',(#9002));\n\
         #9004=SURFACE_STYLE_FILL_AREA(#9003);\n\
         #9005=SURFACE_SIDE_STYLE('',(#9004));\n\
         #9006=SURFACE_STYLE_USAGE(.BOTH.,#9005);\n\
         #9007=PRESENTATION_STYLE_BY_CONTEXT((#9006),#{b});\n\
         #9008=STYLED_ITEM('',(#9007),#{item});\n"
    );
    assert_eq!(
        looks(&with_records(&text, &records)),
        [(0.0, Some(BLUE), false), (80.0, Some(RED), false)]
    );
    let both = vec![(0.0, Some(BLUE), false), (80.0, Some(BLUE), false)];
    let contexts = [
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
    ];
    let got = contexts.map(|kind| {
        let start = text.find("PRESENTATION_STYLE_ASSIGNMENT(").unwrap();
        let end = start + text[start..].find(");").unwrap();
        let old = &text[start..end];
        let context = format!(",#{}", all(kind)[0]);
        let new = old.replace("STYLE_ASSIGNMENT", "STYLE_BY_CONTEXT") + &context;
        looks(&parse(&text.replacen(old, &new, 1)).unwrap().exchange)
    });
    assert_eq!(got, [both.clone(), both]);
}

/// Even a fully transparent placement has its own visibility. The same
/// colour with a different opacity cannot undo a hide of the base styled item.
#[test]
fn opacity_preserves_the_visibility_of_the_shared_styled_item() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let change = OccurrenceStyle {
        colour: Some(Colour::new(BLUE, 0.0, "").unwrap()),
        ..red(&[1])
    };
    let opts = WriteOptions::default()
        .without_validation()
        .with_occurrence_styles([change]);
    let text = save(&parts, 1, &opts);
    let (ex, shown) = read_back(&text);
    let (base, styled) = ex
        .instances()
        .find(|(_, e)| e.name() == "STYLED_ITEM")
        .unwrap();
    let item = styled.params()[2].as_ref_id().unwrap();
    let hidden = text.replacen(
        "DATA;",
        &format!("DATA;\n#9001=INVISIBILITY((#{base}));"),
        1,
    );
    let (ex, both) = read_back(&hidden);
    assert_eq!(both.presentation, presentation(&ex));
    assert_eq!(
        shown.presentation.occurrences,
        both.presentation.occurrences
    );
    assert_eq!(both.read.products.placed.len(), 2);
    assert_eq!(both.presentation.occurrences.len(), 1);
    for placement in &both.read.products.placed {
        let here = path(&both.read.products, placement.instance);
        assert!(!shown.presentation.hidden_at(&here, item));
        assert!(both.presentation.hidden_at(&here, item));
    }
    let changes = both.presentation.occurrences.values().next().unwrap();
    assert_eq!(changes[&item].style.as_ref().unwrap().opacity, Some(0.0));
    assert!(!changes[&item].hidden);
}

#[test]
fn a_split_export_reports_the_external_target_in_the_structure_file() {
    use scx_step::write::{FileNames, plan_files, write_files};

    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let opts = WriteOptions::default()
        .without_validation()
        .with_occurrence_styles([red(&[1])]);
    let planned = run(|cx| plan_files(&parts, 1, &names, &opts, cx)).unwrap();
    let files = run(|cx| write_files(&parts, 1, &names, &opts, cx)).unwrap();
    assert_eq!(planned.structure.omitted, files.structure.omitted);
    assert_eq!(
        files.structure.omitted,
        [(
            1,
            Omitted::OccurrenceStyle {
                at: 0,
                path: vec![1],
                cause: StyleFault::Target,
            }
        )]
    );
    assert!(files.parts[0].written.omitted.is_empty());
    let refused = opts.refusing_unwritable();
    let err = run(|cx| write_files(&parts, 1, &names, &refused, cx)).unwrap_err();
    assert!(matches!(err, WriteError::OccurrenceStyle {
        at: 0, path, cause: StyleFault::Target,
    } if path == [1]));
}

/// A part's own shape holds more than the items it lists: the faces of its solid, and what
/// lies in a shape joined to it. A style in the context of that shape is the part's own
/// there too, and so is one given in two contexts that are both the part's.
#[test]
fn a_style_in_the_parts_own_shape_reaches_its_faces_and_joined_shapes() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let mut parts = pair(&body, &blue);
    parts[2].bodies[0].colour = None;
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let first = |kind: &str| ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
    let solid = first("MANIFOLD_SOLID_BREP");
    let face = first("ADVANCED_FACE");
    let shape = first("ADVANCED_BREP_SHAPE_REPRESENTATION");
    let units = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let placements: Vec<_> = ex
        .instances()
        .filter(|(_, e)| e.name() == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
        .map(|(id, _)| id)
        .collect();
    // #9020 joins #9021, a shape that lists nothing, to the one with the solid.
    let look = |item: u64, contexts: &[u64]| {
        let mut records = format!(
            "#9001=DRAUGHTING_PRE_DEFINED_COLOUR('blue');\n\
             #9002=FILL_AREA_STYLE_COLOUR('',#9001);\n\
             #9003=FILL_AREA_STYLE('',(#9002));\n\
             #9004=SURFACE_STYLE_FILL_AREA(#9003);\n\
             #9005=SURFACE_SIDE_STYLE('',(#9004));\n\
             #9006=SURFACE_STYLE_USAGE(.BOTH.,#9005);\n\
             #9020=SHAPE_REPRESENTATION_RELATIONSHIP('','',#9021,#{shape});\n\
             #9021=SHAPE_REPRESENTATION('',(),#{units});\n\
             #9022=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#9030),#{units});\n"
        );
        let mut styles = Vec::new();
        for (id, to) in (9010..).zip(contexts) {
            records += &format!("#{id}=PRESENTATION_STYLE_BY_CONTEXT((#9006),#{to});\n");
            styles.push(format!("#{id}"));
        }
        records += &format!("#9030=STYLED_ITEM('',({}),#{item});\n", styles.join(","));
        presentation(&with_records(&text, &records))
    };
    // The control: a face painted in one placement is painted there alone.
    let placed = look(face, &placements[1..]);
    assert!(placed.styles.is_empty());
    assert_eq!(placed.occurrences.len(), 1);
    let on = placed.occurrences.values().next().unwrap();
    assert_eq!(on[&face].style.as_ref().unwrap().colour, BLUE);

    let own = [
        ("a face, in the shape", face, vec![shape]),
        ("the solid, in the joined shape", solid, vec![9021]),
        ("the solid, in both its contexts", solid, vec![shape, 9022]),
    ];
    let got = own
        .clone()
        .map(|(what, item, to)| (what, look(item, &to).styles.get(&item).map(|s| s.colour)));
    assert_eq!(got, own.map(|(what, ..)| (what, Some(BLUE))));
}

/// Three plain links close a loop, and the assembly is across a placement.
/// The same edge and vertex belong to every shape in the loop, never to the assembly.
#[test]
fn the_parts_shape_reaches_edges_and_vertices_but_stops_at_a_placement() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let first = |kind: &str| ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
    let shape = first("ADVANCED_BREP_SHAPE_REPRESENTATION");
    let units = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let colour = first("SURFACE_STYLE_USAGE");
    let link = first("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION");
    let rel = ex.get(link).unwrap().params()[0].as_ref_id().unwrap();
    let assembly = ex
        .get(rel)
        .unwrap()
        .record("REPRESENTATION_RELATIONSHIP")
        .unwrap()[3]
        .as_ref_id()
        .unwrap();
    let at = |item: u64, context: u64| {
        let records = format!(
            "#9100=SHAPE_REPRESENTATION('',(),#{units});\n\
             #9101=SHAPE_REPRESENTATION('',(),#{units});\n\
             #9102=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{shape},#9100);\n\
             #9103=SHAPE_REPRESENTATION_RELATIONSHIP('','',#9100,#9101);\n\
             #9104=SHAPE_REPRESENTATION_RELATIONSHIP('','',#9101,#{shape});\n\
             #9105=PRESENTATION_STYLE_BY_CONTEXT((#{colour}),#{context});\n\
             #9106=STYLED_ITEM('',(#9105),#{item});"
        );
        presentation(&with_records(&text, &records))
    };
    for item in [first("EDGE_CURVE"), first("VERTEX_POINT")] {
        let own = at(item, 9101);
        assert!(own.unresolved.is_empty());
        assert_eq!(own.styles[&item].colour, BLUE);
        let other = at(item, assembly);
        assert!(!other.styles.contains_key(&item));
        assert!(other.occurrences.is_empty());
        assert_eq!(other.unresolved[&9106], [assembly]);
    }
}

/// Only the full import hands out the resolved override. A caller keeping
/// just the lightweight read and its nets can still recover that record.
#[test]
fn the_lightweight_read_keeps_a_body_override_in_its_nets() {
    use scx_step::nets::{self, Limits};

    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let opts = WriteOptions::default()
        .without_validation()
        .with_occurrence_styles([red(&[1])]);
    let (ex, full) = read_back(&save(&parts, 1, &opts));
    assert_eq!(full.presentation.occurrences.len(), 1);
    let id = ex
        .instances()
        .find(|(_, e)| e.name() == OVERRIDE)
        .unwrap()
        .0;
    let options = ReadOptions::default();
    let light = read(&ex, &options).unwrap();
    assert!(
        light
            .report
            .warnings
            .iter()
            .any(|w| { matches!(w, ImportWarning::Unused { first, .. } if *first == id) })
    );
    let kept = nets::read(&ex, &options, &Limits::default()).unwrap();
    assert!(kept.left_out().is_empty());
    assert!(kept.iter().any(|net| net.records().contains(&id)));
}

/// A body and a layer name no placement. A style in the context of the solid that is the
/// target or holds it, or of a layer the target or its styled item is on, is the part's own.
/// A solid the target is no part of, or a layer it is not on, gives nothing.
#[test]
fn a_style_in_the_context_of_a_body_or_a_layer_is_the_parts_own() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let first = |kind: &str| ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
    let solid = first("MANIFOLD_SOLID_BREP");
    let face = first("ADVANCED_FACE");
    let colour = first("SURFACE_STYLE_USAGE");
    // The base style of the solid goes, so that only #9105 can colour it.
    let base = first("STYLED_ITEM");
    let bare = text.replacen(
        &format!("#{base}=STYLED_ITEM("),
        &format!("#{base}=GONE("),
        1,
    );
    let look = |item: u64, context: u64, on: u64| {
        let records = format!(
            "#9100=PRESENTATION_LAYER_ASSIGNMENT('L','',(#{on}));\n\
             #9101=CLOSED_SHELL('',());\n\
             #9102=MANIFOLD_SOLID_BREP('other',#9101);\n\
             #9104=PRESENTATION_STYLE_BY_CONTEXT((#{colour}),#{context});\n\
             #9105=STYLED_ITEM('',(#9104),#{item});"
        );
        presentation(&with_records(&bare, &records))
    };
    for (item, context, on) in [
        (solid, solid, 9102),
        (face, solid, 9102),
        (solid, 9100, 9105),
        (face, 9100, face),
    ] {
        let own = look(item, context, on);
        assert_eq!(own.styles[&item].colour, BLUE);
        assert!(own.unresolved.is_empty() && own.occurrences.is_empty());
    }
    for (context, on) in [(9102, 9102), (9100, solid)] {
        let other = look(face, context, on);
        assert_eq!(other.unresolved[&9105], [context]);
        assert!(other.styles.is_empty() && other.occurrences.is_empty());
    }
}

// Two synthetic 10 × 8 mm sheets, 3 mm apart, with the upper face styled in
// the context of the lower sheet.
const SHEETS: &str = include_str!("../data/local_spline_style.step");

/// A bad control point on the lower sheet
/// must not make the upper face a member of the lower sheet for colour or hiding.
#[test]
fn a_bad_control_point_cannot_colour_or_hide_a_face_on_another_sheet() {
    use scx_step::{BuildError, LocalSplineFault};

    // The same patch as a complex instance.
    let complex = SHEETS
        .replace(
            "=LOCALLY_REFINED_SPLINE_SURFACE('',(",
            "=(BOUNDED_SURFACE() GEOMETRIC_REPRESENTATION_ITEM() LOCALLY_REFINED_SPLINE_SURFACE((",
        )
        .replace(
            ".F.,.F.,.F.,((0.,1.),(0.,1.)));",
            ".F.,.F.,.F.,((0.,1.),(0.,1.))) REPRESENTATION_ITEM('') SURFACE());",
        );
    assert!(complex.contains("SURFACE());"));
    // An edge of the face on a locally refined curve, simple and complex.
    const LINE: &str = "#104=LINE('',#100,#103);";
    assert!(SHEETS.contains(LINE));
    let own = "(#901,#902),(0.,1.),(#100,#120),(1.,1.),.F.,.LR_B_SPLINE.,.F.,(0.,1.)";
    let curved = SHEETS.replace(
        LINE,
        &format!("#104=LOCALLY_REFINED_SPLINE_CURVE('',{own});"),
    );
    let complex_curve = SHEETS.replace(
        LINE,
        &format!(
            "#104=(BOUNDED_CURVE() CURVE() GEOMETRIC_REPRESENTATION_ITEM()
LOCALLY_REFINED_SPLINE_CURVE({own}) REPRESENTATION_ITEM(''));"
        ),
    );
    let surface = ("(#910,#911,#912,#913)", "(#1012,#911,#912,#913)");
    let curve = ("(#100,#120)", "(#1012,#120)");
    for (sheets, (good, bad), bad_point) in [
        (SHEETS, surface, false),
        (SHEETS, surface, true),
        (complex.as_str(), surface, false),
        (complex.as_str(), surface, true),
        (curved.as_str(), curve, false),
        (curved.as_str(), curve, true),
        (complex_curve.as_str(), curve, false),
        (complex_curve.as_str(), curve, true),
    ] {
        for context in [10, 1010] {
            let mut text = sheets.replace("(#9006),#10)", &format!("(#9006),#{context})"));
            if bad_point {
                assert!(text.contains(good));
                text = text.replace(good, bad);
            }
            let ex = parse(&text).unwrap().exchange;
            let look = presentation(&ex);
            let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
            assert_eq!(imp.presentation, look);
            assert!(look.occurrences.is_empty());
            if context == 10 {
                assert_eq!(look.unresolved.len(), 1);
                assert_eq!(look.unresolved[&9008], [10]);
                assert!(look.styles.is_empty() && look.invisible.is_empty());
            } else {
                assert!(look.unresolved.is_empty());
                assert_eq!(look.styles[&1012].colour, RED);
                assert!(look.invisible.contains(&1012));
            }

            let upper = imp.built.iter().find(|b| b.entity == 1010).unwrap();
            let [(1012, face)] = upper.faces[..] else {
                panic!("expected face #1012 on sheet #1010");
            };
            assert!(upper.body.face(face).is_some());
            if bad_point {
                assert_eq!(imp.built.len(), 1);
                assert_eq!(imp.unbuilt.len(), 1);
                assert_eq!(imp.unbuilt[0].entity, 10);
                assert!(matches!(
                    imp.unbuilt[0].why,
                    BuildError::LocalSpline {
                        face: 12,
                        surface: 920,
                        cause: LocalSplineFault::Support,
                        ..
                    } | BuildError::LocalCurve {
                        user: 106,
                        curve: 104,
                        cause: LocalSplineFault::Support,
                        ..
                    }
                ));
            } else {
                assert!(imp.unbuilt.is_empty());
                let lower = imp.built.iter().find(|b| b.entity == 10).unwrap();
                assert!(matches!(lower.faces[..], [(12, _)]));
            }
        }
    }
}

#[test]
fn only_the_control_point_list_makes_a_point_part_of_a_local_patch() {
    // #910 is a control point. Name the upper sheet's #1100 in place of
    // a basis function: its type alone cannot make it a control point.
    let text = SHEETS.replacen("(#901,#902,", "(#1100,#902,", 1);
    for point in [910, 1100] {
        let file = text.replace("(#9007),#1012", &format!("(#9007),#{point}"));
        let look = presentation(&parse(&file).unwrap().exchange);
        if point == 910 {
            assert_eq!(look.styles[&point].colour, RED);
            assert!(look.invisible.contains(&point));
        } else {
            assert_eq!(look.unresolved[&9008], [10]);
            assert!(look.styles.is_empty() && look.invisible.is_empty());
        }
    }
}

/// The same with an ordinary spline, a plane and an edge's line on the lower sheet: whatever
/// refers wrongly to the upper face there, a style in the lower sheet's context is not the face's.
#[test]
fn no_wrong_reference_in_a_curve_or_surface_makes_another_sheets_face_its_own() {
    let start = SHEETS.find("#920=").unwrap();
    let end = SHEETS.find("#1010=").unwrap();
    let on = |surface: &str| format!("{}{surface}\n{}", &SHEETS[..start], &SHEETS[end..]);
    let spline = |first: u64| {
        on(&format!(
            "#920=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{first},#912),(#911,#913)),.UNSPECIFIED.,
.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);"
        ))
    };
    let rational = |first: u64| {
        on(&format!(
            "#920=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#{first},#912),(#911,#913)),
.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)
GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,1.)))
REPRESENTATION_ITEM('') SURFACE());"
        ))
    };
    let plane = |origin: u64| {
        on(&format!(
            "#920=PLANE('',#921);\n#921=AXIS2_PLACEMENT_3D('',#{origin},#1922,#1923);"
        ))
    };
    let line = |start: u64| SHEETS.replace("LINE('',#100,", &format!("LINE('',#{start},"));
    type File<'a> = &'a dyn Fn(u64) -> String;
    let files: [(&str, File<'_>, u64); 4] = [
        ("spline", &spline, 910),
        ("rational spline", &rational, 910),
        ("plane", &plane, 100),
        ("line", &line, 100),
    ];
    for (kind, file, good) in files {
        for wrong in [good, 1012, 1106] {
            let text = file(wrong);
            if wrong == good {
                // The point the good file has there is the lower sheet's own.
                let point = text.replace("(#9007),#1012", &format!("(#9007),#{good}"));
                let look = presentation(&parse(&point).unwrap().exchange);
                assert_eq!(look.styles[&good].colour, RED, "{kind}");
            }
            let targets: &[u64] = if wrong == good {
                &[1012]
            } else {
                &[1012, wrong]
            };
            for target in targets {
                let text = text.replace("(#9007),#1012", &format!("(#9007),#{target}"));
                let ex = parse(&text).unwrap().exchange;
                let look = presentation(&ex);
                assert_eq!(look.unresolved[&9008], [10], "{kind} #{wrong} #{target}");
                assert!(look.styles.is_empty() && look.invisible.is_empty());
                let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
                assert_eq!(imp.presentation, look, "{kind} #{wrong} #{target}");
                assert!(imp.built.iter().any(|b| b.entity == 1010), "{kind}");
                assert_eq!(imp.built.iter().any(|b| b.entity == 10), wrong == good);
            }
        }
    }
}

/// A face of the upper sheet named where a number, a point, a surface or a knot stands, or
/// through a solid swept from it: none makes it, or its corner, a part of the lower sheet.
#[test]
fn no_detour_from_the_lower_sheet_reaches_the_upper_face() {
    let start = SHEETS.find("#920=").unwrap();
    let end = SHEETS.find("#1010=").unwrap();
    let on = |surface: &str| format!("{}{surface}\n{}", &SHEETS[..start], &SHEETS[end..]);
    let knots = |wrong: &str| {
        on(&format!(
            "#920=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#910,#912),(#911,#913)),.UNSPECIFIED.,
.F.,.F.,.F.,(2,2),(2,2),({wrong},1.),(0.,1.),.UNSPECIFIED.);"
        ))
    };
    let swapped = |from: &str, to: &str| {
        assert_eq!(SHEETS.matches(from).count(), 1, "{from}");
        SHEETS.replace(from, to)
    };
    let body = |body: &str| {
        let lower = "SHELL_BASED_SURFACE_MODEL('',(#11));";
        swapped(&format!("#10={lower}"), &format!("#10={body};"))
    };
    let shell = |shell: &str| {
        swapped(
            "#11=OPEN_SHELL('',(#12))",
            &format!("#11=OPEN_SHELL({shell})"),
        )
    };
    let turned = |derived: &str| {
        let shell = format!(
            "#11=({derived} ORIENTED_OPEN_SHELL(#9911,.T.) REPRESENTATION_ITEM('')
TOPOLOGICAL_REPRESENTATION_ITEM());\n#9911=OPEN_SHELL('',(#12));"
        );
        swapped("#11=OPEN_SHELL('',(#12));", &shell)
    };
    for (kind, text, target) in [
        (
            "a control point's coordinate",
            swapped(
                "#910=CARTESIAN_POINT('',(0.,",
                "#910=CARTESIAN_POINT('',(#1012,",
            ),
            1012,
        ),
        (
            "an edge's direction",
            swapped("#102=DIRECTION('',(1.,", "#102=DIRECTION('',(#1012,"),
            1012,
        ),
        (
            "a plane on a solid",
            on("#920=PLANE('',#921);\n#921=EXTRUDED_FACE_SOLID('',#1012,#1922,3.);"),
            1012,
        ),
        (
            "a placement on a solid",
            on(
                "#920=PLANE('',#921);\n#921=AXIS2_PLACEMENT_3D('',#922,#1922,#1923);
#922=REVOLVED_FACE_SOLID('',#1012,#923,1.);\n#923=AXIS1_PLACEMENT('',#100,#1922);",
            ),
            1012,
        ),
        ("a knot, the face", knots("#1012"), 1012),
        ("a knot, a point", knots("#1100"), 1100),
        (
            "a face's surface",
            swapped("(#13),#920,", "(#13),#1012,"),
            1012,
        ),
        (
            "a face's surface, a solid",
            on("#920=EXTRUDED_FACE_SOLID('',#1012,#1922,3.);"),
            1012,
        ),
        ("the root of a tree", body("CSG_SOLID('',#1012)"), 1012),
        (
            "what a replica is of",
            body("SOLID_REPLICA('',#1012,#1920)"),
            1012,
        ),
        ("a shell's name", shell("#1012,(#12)"), 1012),
        (
            "which way a turned face lies",
            shell("'',(#12,#15));\n#15=ORIENTED_FACE('',*,#12,#1012"),
            1012,
        ),
        (
            "which way, in a complex instance",
            shell("'',(#12,#15));\n#15=(FACE(*) ORIENTED_FACE(#12,#1012) REPRESENTATION_ITEM('')"),
            1012,
        ),
        (
            "the faces of a turned shell, all in their own record",
            turned("CONNECTED_FACE_SET('',(#1012)) OPEN_SHELL()"),
            1012,
        ),
        (
            "the faces of a turned shell, in the record between",
            turned("CONNECTED_FACE_SET(*) OPEN_SHELL('',(#1012))"),
            1012,
        ),
        ("the name of an operator", moved("#1100", "1."), 1100),
        ("the scale of an operator", moved("''", "#1100"), 1100),
        (
            "a body's name",
            body("SHELL_BASED_SURFACE_MODEL(#1012,(#11))"),
            1012,
        ),
    ] {
        let text = text.replace("(#9007),#1012", &format!("(#9007),#{target}"));
        let ex = parse(&text).unwrap().exchange;
        let look = presentation(&ex);
        assert_eq!(look.unresolved.get(&9008), Some(&vec![10]), "{kind}");
        assert!(
            look.styles.is_empty() && look.invisible.is_empty(),
            "{kind}"
        );
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        assert_eq!(imp.presentation, look, "{kind}");
        // The lower sheet is built or refused as before: a wrong name does not stop it.
        let upper = imp.built.iter().find(|b| b.entity == 1010).unwrap();
        assert!(matches!(upper.faces[..], [(1012, _)]), "{kind}");
    }
}

/// The lower sheet as a replica of a solid swept from its face, moved by an operator of this
/// name and scale.
fn moved(name: &str, scale: &str) -> String {
    let lower = "#10=SHELL_BASED_SURFACE_MODEL('',(#11));";
    assert_eq!(SHEETS.matches(lower).count(), 1);
    let replica = format!(
        "#10=SOLID_REPLICA('',#9901,#9902);\n#9901=EXTRUDED_FACE_SOLID('',#12,#102,2.);
#9902=CARTESIAN_TRANSFORMATION_OPERATOR_3D({name},#102,$,#100,{scale},$);"
    );
    SHEETS.replace(lower, &replica)
}

/// What a body has by the right attribute is its own, through each kind of body and shell.
#[test]
fn a_face_that_a_body_has_by_its_own_attributes_takes_its_style() {
    for (kind, from, to) in [
        ("a shell", "(#12));", "(#1012));"),
        (
            "a turned face",
            "(#12));",
            "(#15));\n#15=ORIENTED_FACE('',*,#1012,.F.);",
        ),
        (
            "a turned face, complex",
            "(#12));",
            "(#15));\n#15=(FACE(*) ORIENTED_FACE(#1012,.F.) REPRESENTATION_ITEM(''));",
        ),
        (
            "a turned shell",
            "(#11));",
            "(#16));\n#16=ORIENTED_OPEN_SHELL('',*,#1011,.F.);",
        ),
    ] {
        assert_eq!(SHEETS.matches(from).count(), 1, "{from}");
        let look = presentation(&parse(&SHEETS.replace(from, to)).unwrap().exchange);
        assert!(look.unresolved.is_empty(), "{kind}");
        assert_eq!(look.styles[&1012].colour, RED, "{kind}");
        assert!(look.invisible.contains(&1012), "{kind}");
    }
    // The origin of an operator is the body's.
    let origin = moved("''", "1.").replace("(#9007),#1012", "(#9007),#100");
    let look = presentation(&parse(&origin).unwrap().exchange);
    assert!(look.unresolved.is_empty());
    assert_eq!(look.styles[&100].colour, RED);
    let lower = "#10=SHELL_BASED_SURFACE_MODEL('',(#11));";
    assert_eq!(SHEETS.matches(lower).count(), 1);
    for body in [
        "#10=EXTRUDED_FACE_SOLID('',#1012,#1922,3.);",
        "#10=SOLID_REPLICA('',#17,#1920);\n#17=EXTRUDED_FACE_SOLID('',#1012,#1922,3.);",
    ] {
        let look = presentation(&parse(&SHEETS.replace(lower, body)).unwrap().exchange);
        assert!(look.unresolved.is_empty(), "{body}");
        assert_eq!(look.styles[&1012].colour, RED, "{body}");
    }
}

/// Placement colours as Open CASCADE writes them: each usage has a `SHAPE_REPRESENTATION` of
/// its own, which holds an axis system alone, and an `OVER_RIDING_STYLED_ITEM` over the
/// block's colour has its style by context in it. A is green, B red, and the block blue.
#[test]
fn a_colour_in_the_context_of_a_usages_own_shape_is_that_placements() {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let parts = pair(&body, &blue);
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let all = |kind: &str| -> Vec<u64> {
        let of = ex.instances().filter(|(_, e)| e.name() == kind);
        of.map(|(id, _)| id).collect()
    };
    let base = all("STYLED_ITEM")[0];
    let solid = all("MANIFOLD_SOLID_BREP")[0];
    let shape = all("ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let units = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let axes = all("AXIS2_PLACEMENT_3D")[0];
    let mut records = String::new();
    for ((k, link), colour) in (0..)
        .zip(all("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"))
        .zip(["green", "red"])
    {
        let of = ex.get(link).unwrap().params()[1].as_ref_id().unwrap();
        let n = |i: u64| 9100 + 20 * k + i;
        records += &format!(
            "#{}=DRAUGHTING_PRE_DEFINED_COLOUR('{colour}');\n\
             #{}=FILL_AREA_STYLE_COLOUR('',#{});\n\
             #{}=FILL_AREA_STYLE('',(#{}));\n\
             #{}=SURFACE_STYLE_FILL_AREA(#{});\n\
             #{}=SURFACE_SIDE_STYLE('',(#{}));\n\
             #{}=SURFACE_STYLE_USAGE(.BOTH.,#{});\n\
             #{}=SHAPE_REPRESENTATION('',(#{axes}),#{units});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{of},#{});\n\
             #{}=PRESENTATION_STYLE_BY_CONTEXT((#{}),#{});\n\
             #{}=OVER_RIDING_STYLED_ITEM('overriding color',(#{}),#{solid},#{base});\n",
            n(0),
            n(1),
            n(0),
            n(2),
            n(1),
            n(3),
            n(2),
            n(4),
            n(3),
            n(5),
            n(4),
            n(6),
            n(7),
            n(6),
            n(8),
            n(5),
            n(6),
            n(9),
            n(8),
        );
    }
    let ex = with_records(&text, &records);
    let look = presentation(&ex);
    assert!(look.unresolved.is_empty(), "{:?}", look.unresolved);
    assert_eq!(look.styles[&solid].colour, BLUE);
    assert_eq!(
        looks(&ex),
        [
            (0.0, Some([0.0, 1.0, 0.0]), false),
            (80.0, Some(RED), false)
        ]
    );
}

/// One surface colour as a chain of six records from `at`, the last what an assignment
/// lists. A transparency hangs beside the fill, as far down as any other's.
fn chain(at: u64, name: &str, transparency: Option<f64>) -> String {
    let n = |i: u64| at + i;
    let clear = transparency.map_or(String::new(), |t| {
        format!(
            "#{}=SURFACE_STYLE_TRANSPARENT({t:?});\n\
             #{}=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#{},(#{}));\n",
            n(6),
            n(7),
            n(0),
            n(6),
        )
    });
    let beside = transparency.map_or(String::new(), |_| format!(",#{}", n(7)));
    format!(
        "#{}=DRAUGHTING_PRE_DEFINED_COLOUR('{name}');\n\
         #{}=FILL_AREA_STYLE_COLOUR('',#{});\n\
         #{}=FILL_AREA_STYLE('',(#{}));\n\
         #{}=SURFACE_STYLE_FILL_AREA(#{});\n\
         #{}=SURFACE_SIDE_STYLE('',(#{}{beside}));\n\
         #{}=SURFACE_STYLE_USAGE(.BOTH.,#{});\n{clear}",
        n(0),
        n(1),
        n(0),
        n(2),
        n(1),
        n(3),
        n(2),
        n(4),
        n(3),
        n(5),
        n(4),
    )
}

/// The pair with no colour of its own, and in it one face, the shape that holds it, and the
/// usage and the placement of A and of B.
fn bare_pair() -> (String, u64, u64, [u64; 2], [u64; 2]) {
    let body = block([0.0; 3], [30.0, 20.0, 10.0]);
    let blue = Colour::opaque(BLUE).unwrap();
    let mut parts = pair(&body, &blue);
    parts[2].bodies[0].colour = None;
    let text = save(&parts, 1, &WriteOptions::default().without_validation());
    let ex = parse(&text).unwrap().exchange;
    let all = |kind: &str| -> Vec<u64> {
        let of = ex.instances().filter(|(_, e)| e.name() == kind);
        of.map(|(id, _)| id).collect()
    };
    let usages = all("NEXT_ASSEMBLY_USAGE_OCCURRENCE").try_into().unwrap();
    let links = all("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION");
    let face = all("ADVANCED_FACE")[0];
    let shape = all("ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    (text, face, shape, usages, links.try_into().unwrap())
}

/// One styled item lists an ordinary blue and a red bound to B. The blue stays the part's
/// and only the red goes to B, with the opacity each has, whichever is listed first.
#[test]
fn an_ordinary_colour_beside_a_placements_own_stays_the_parts() {
    let (text, face, _, [a, b], links) = bare_pair();
    let see = |tail: &str, list: &str, context: u64, clear: [Option<f64>; 2]| {
        let records = format!(
            "{}{}#9010=PRESENTATION_STYLE_ASSIGNMENT((#9005));\n\
             #9011=PRESENTATION_STYLE_BY_CONTEXT((#9105),#{context});\n\
             #9029=STYLED_ITEM('',(),#{face});\n\
             #9030={}('',({list}),#{face}{tail});\n",
            chain(9000, "blue", clear[0]),
            chain(9100, "red", clear[1]),
            if tail.is_empty() {
                "STYLED_ITEM"
            } else {
                "OVER_RIDING_STYLED_ITEM"
            },
        );
        presentation(&with_records(&text, &records))
    };
    let at = |look: &Presentation, usage: u64| {
        let style = look.style_at(&[usage], face);
        style.map(|s| (s.colour, s.opacity))
    };
    for tail in ["", ",#9029"] {
        for list in ["#9010,#9011", "#9011,#9010"] {
            for clear in [[None, None], [Some(0.5), Some(0.25)], [Some(0.5), None]] {
                let look = see(tail, list, links[1], clear);
                let opacity = clear.map(|t| t.map(|t| 1.0 - t));
                assert_eq!(at(&look, a), Some((BLUE, opacity[0])), "{tail} {list}");
                assert_eq!(at(&look, b), Some((RED, opacity[1])), "{tail} {list}");
                assert!(look.unresolved.is_empty());
            }
            // A placement the file does not have: its red is named, and the blue is kept.
            let look = see(tail, list, 9999, [None, Some(0.25)]);
            assert_eq!(at(&look, a), Some((BLUE, None)), "{tail} {list}");
            assert_eq!(at(&look, b), Some((BLUE, None)), "{tail} {list}");
            assert_eq!(look.unresolved[&9030], [9999]);
        }
    }
}

/// Hiding a styled item that gives the part its blue and B its red hides the part, so both
/// placements. One that styles B alone, and a hide in the context of B, leave A in sight.
#[test]
fn hiding_a_styled_item_of_a_part_and_a_placement_hides_both() {
    let (text, face, shape, [a, b], links) = bare_pair();
    let hidden = |list: &str, hide: &str| {
        let records = format!(
            "{}{}#9010=PRESENTATION_STYLE_ASSIGNMENT((#9005));\n\
             #9011=PRESENTATION_STYLE_BY_CONTEXT((#9105),#{});\n\
             #9012=PRESENTATION_STYLE_BY_CONTEXT((#9005),#{shape});\n\
             #9030=STYLED_ITEM('',({list}),#{face});\n\
             #9031=PRESENTATION_LAYER_ASSIGNMENT('L','',(#9030));\n\
             #9032={hide};\n",
            chain(9000, "blue", None),
            chain(9100, "red", None),
            links[1],
        );
        let look = presentation(&with_records(&text, &records));
        assert!(look.unresolved.is_empty(), "{:?}", look.unresolved);
        assert_eq!(look.style_at(&[b], face).unwrap().colour, RED);
        [a, b].map(|usage| look.hidden_at(&[usage], face))
    };
    let on_b = format!("CONTEXT_DEPENDENT_INVISIBILITY((#9030),#{})", links[1]);
    for list in ["#9012,#9011", "#9010,#9011"] {
        for hide in ["INVISIBILITY((#9030))", "INVISIBILITY((#9031))"] {
            assert_eq!(hidden(list, hide), [true, true], "{list} {hide}");
        }
        assert_eq!(hidden(list, &on_b), [false, true], "{list}");
    }
    assert_eq!(hidden("#9011", "INVISIBILITY((#9030))"), [false, true]);
}
