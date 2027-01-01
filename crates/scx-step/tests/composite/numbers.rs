// Written for solidcorex. Apache-2.0.
//! The number of a placed body is its place in the list all of them once stood in: the bodies of
//! alternative shapes and of layers among the others.

use scx_step::{ImportWarning, Imported, MAX_PLACED, OldPlaces, PlacedBody, World};

use super::file::{FOUR, File, plate};

/// A placement as the old list had it: the occurrence that places the instance, or the
/// definition of a root; the body; and the mapped items it is reached through.
type Old = (u64, u64, &'static [u64]);

impl File {
    /// A shape of `items` in the context `context`.
    fn rep(&mut self, items: &[u64], context: u64) -> u64 {
        let items: Vec<_> = items.iter().map(|i| format!("#{i}")).collect();
        self.add(format!(
            "SHAPE_REPRESENTATION('',({}),#{context})",
            items.join(",")
        ))
    }

    /// `rep` as an alternative shape of `of`.
    fn alternative(&mut self, of: u64, rep: u64) {
        let shape = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{of})"));
        let given = self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{rep})"));
        self.add(format!(
            "NAME_ATTRIBUTE('alternative shape representation',#{given})"
        ));
    }

    /// A copy of `rep`, where it is.
    fn copy(&mut self, rep: u64) -> u64 {
        let o = self.point([0.0; 3]);
        let at = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
        let map = self.add(format!("REPRESENTATION_MAP(#{at},#{rep})"));
        self.add(format!("MAPPED_ITEM('',#{map},#{at})"))
    }

    /// Says that two representations are one shape.
    fn same(&mut self, a: u64, b: u64) {
        self.add(format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b})"
        ));
    }

    fn sheets<const N: usize>(&mut self) -> [u64; N] {
        core::array::from_fn(|i| self.sheet([10.0, 10.0], i as f64))
    }
}

/// The representations of one part: an alternative, the main shape and another alternative, by
/// id in this order, each with a sheet of its own.
fn around() -> File {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let [a, b, c] = f.sheets();
    let reps = [a, b, c].map(|s| f.rep(&[s], 4));
    f.shape(part, reps[1]);
    f.alternative(part, reps[0]);
    f.alternative(part, reps[2]);
    f
}

/// Copies of one source in the main shape and in the alternative before it, between sheets of
/// their own. The source has two sheets and a copy of a third.
fn copies() -> File {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let [a, b, c, d, e] = f.sheets();
    let last = f.rep(&[e], 4);
    let inner = f.copy(last);
    let source = f.rep(&[c, inner, d], 4);
    let (one, two) = (f.copy(source), f.copy(source));
    let simple = f.rep(&[one, a], 4);
    let main = f.rep(&[b, two, one], 4);
    f.shape(part, main);
    f.alternative(part, simple);
    f
}

/// One sheet in the main shape and in the alternatives before and after it, and one in the two
/// alternatives only.
fn shared() -> File {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let [a, b, c] = f.sheets();
    let first = f.rep(&[a, b], 4);
    let main = f.rep(&[c, b], 4);
    let last = f.rep(&[b, a], 4);
    f.shape(part, main);
    f.alternative(part, first);
    f.alternative(part, last);
    f
}

/// A plate with plies, an alternative before and one after a second shape of it, which is related
/// to a ply's.
fn laminate_and_shape() -> (File, u64) {
    let mut p = plate("PLY_LAMINATE", &FOUR[..2], 0.0);
    let f = &mut p.file;
    let [a, b, c, d] = f.sheets();
    let first = f.rep(&[a], 4);
    let laid = f.laid(c);
    let own = f.rep(&[b], 4);
    let last = f.rep(&[d], 4);
    f.shape(p.part, own);
    f.aspect(p.plies[0], "cutouts", laid);
    f.same(own, laid);
    f.alternative(p.part, first);
    f.alternative(p.part, last);
    (p.file, own)
}

/// The plate alone.
fn laminate() -> File {
    laminate_and_shape().0
}

/// A part with an alternative before its main shape, used twice, beside a sheet of the assembly.
fn twice() -> File {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let (_, whole) = f.product("whole", "assembly");
    let [a, b, c] = f.sheets();
    let simple = f.rep(&[a, b], 4);
    let main = f.rep(&[b], 4);
    let frame = f.rep(&[c], 4);
    f.shape(part, main);
    f.alternative(part, simple);
    f.shape(whole, frame);
    f.uses(whole, part);
    f.uses(whole, part);
    f
}

/// `side` copies a shape of `block`, the main one or its alternative, which the file relates to
/// each other or not.
fn copied(main: bool, related: bool) -> File {
    let mut f = File::new();
    let (_, block) = f.product("block", "part");
    let (_, side) = f.product("side", "part");
    let [a, b] = f.sheets();
    let simple = f.rep(&[a], 4);
    let own = f.rep(&[b], 4);
    f.shape(block, own);
    f.alternative(block, simple);
    if related {
        f.same(own, simple);
    }
    let copy = f.copy(if main { own } else { simple });
    let copies = f.rep(&[copy], 4);
    f.shape(side, copies);
    f
}

/// The entries of a tree with their lists: `P` for the parts' bodies, `A` for those of
/// alternatives, `C` for those of construction geometry, `L` for those only the old list placed.
fn entries(read: &Imported) -> Vec<(char, &PlacedBody)> {
    let tree = &read.products;
    let lists = [
        ('P', &tree.placed),
        ('A', &tree.alternatives),
        ('C', &tree.placed_construction),
        ('L', &tree.placed_layers),
    ];
    let mut all: Vec<_> = lists
        .iter()
        .flat_map(|(l, of)| of.iter().map(move |p| (*l, p)))
        .collect();
    all.sort_by_key(|(_, p)| p.number);
    all
}

/// The file's tree gives `old`, the bodies in the order in which a141f51a92 placed them, by the
/// numbers, and `bodies`, the bodies it read. The lists the old places are in now are `lists`,
/// with a `-` for a place that is gone; `new` are those of the bodies that had none.
#[track_caller]
fn as_once(f: &File, old: &[Old], bodies: &[u64], lists: &str, new: &str) -> Imported {
    let read = f.imported();
    let tree = &read.products;
    assert_eq!(tree.old_places, OldPlaces::Counted(old.len()));
    let mut found = vec!['-'; old.len()];
    let mut past = String::new();
    let mut last = None;
    for (list, p) in entries(&read) {
        assert!(last < Some(p.number), "{} twice", p.number);
        last = Some(p.number);
        let i = &tree.instances[p.instance];
        let at = i.by.as_ref();
        let at = at.map_or(tree.parts[i.part].definition, |by| by.entity);
        if let Some(&was) = old.get(p.number) {
            assert_eq!((at, p.body, &p.mapped_by[..]), was, "{}", p.number);
            found[p.number] = list;
        } else {
            past.push(list);
        }
        let shape = &tree.shapes[p.shape];
        assert_eq!(shape.part, i.part);
        if list != 'L' {
            assert_eq!(shape.alternative, list == 'A');
        }
    }
    assert_eq!(
        (found.iter().collect::<String>(), &*past),
        (lists.into(), new)
    );
    let all: Vec<_> = (0..bodies.len())
        .map(|n| read.numbered(n).unwrap().entity)
        .collect();
    assert_eq!(all, bodies);
    assert_eq!(read.numbered(bodies.len()), None);
    read
}

/// An alternative before the main shape by id and one after it.
#[test]
fn alternatives_around_the_main_shape_keep_their_places() {
    let old: &[Old] = &[(23, 61, &[]), (23, 99, &[]), (23, 137, &[])];
    as_once(&around(), old, &[61, 99, 137], "APA", "");
}

/// A body of several types in the shape of a layer, which 0.8.0 took for none, moves none of the
/// others: neither their places nor their numbers by the rule of 0.8.0.
#[test]
fn a_body_of_several_types_in_a_layer_moves_no_other() {
    let file = |listed: bool| {
        let mut p = plate("PLY_LAMINATE", &FOUR[..2], 0.0);
        let f = &mut p.file;
        let [a, b, c] = f.sheets();
        // The shell of a sheet is the record before it.
        let several = f.add(format!(
            "(GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')\
             SHELL_BASED_SURFACE_MODEL((#{})))",
            c - 1
        ));
        let items = if listed {
            format!("#{several},#{c}")
        } else {
            format!("#{c}")
        };
        let laid = f.add(format!(
            "(COMPOSITE_SHEET_REPRESENTATION()MANIFOLD_SURFACE_SHAPE_REPRESENTATION()\
             REPRESENTATION('',({items}),#4)SHAPE_REPRESENTATION())"
        ));
        let own = f.rep(&[b], 4);
        let last = f.rep(&[a], 4);
        f.shape(p.part, own);
        f.aspect(p.plies[0], "cutouts", laid);
        f.same(own, laid);
        f.alternative(p.part, last);
        (p.file.imported_as_0_8(), several)
    };
    let (now, several) = file(true);
    let (was, _) = file(false);
    let places = |read: &Imported| -> Vec<_> {
        let all = entries(read).into_iter();
        let all = all.filter(|(_, p)| p.body != several);
        all.map(|(list, p)| (list, p.body, p.number)).collect()
    };
    assert_eq!(places(&now), places(&was));
    assert_eq!(now.products.old_places, was.products.old_places);
    let bodies = |read: &Imported| -> Vec<_> {
        let all = read.bodies.iter().chain(&read.layers);
        let mut all: Vec<_> = all.map(|b| (b.number, b.entity)).collect();
        all.sort_unstable();
        all
    };
    let mut want = bodies(&was);
    assert_eq!(want.last().map(|b| b.0), Some(5));
    want.push((6, several));
    assert_eq!(bodies(&now), want);
}

/// The mapped bodies of both shapes: their own representation is the same in each, so the old
/// order is not that of the representations they are listed by.
#[test]
fn mapped_bodies_of_both_shapes_keep_their_places() {
    let old: &[Old] = &[
        (23, 137, &[223]),
        (23, 213, &[223, 218]),
        (23, 175, &[223]),
        (23, 61, &[]),
        (23, 99, &[]),
        (23, 137, &[227]),
        (23, 213, &[227, 218]),
        (23, 175, &[227]),
    ];
    as_once(&copies(), old, &[213, 137, 175, 61, 99], "PPPAPPPP", "AAA");
}

/// A body of both shapes had one place, which the main shape has now; one of two alternatives
/// has it in the first.
#[test]
fn a_body_of_two_shapes_has_one_old_place() {
    let old: &[Old] = &[(23, 61, &[]), (23, 99, &[]), (23, 137, &[])];
    as_once(&shared(), old, &[61, 99, 137], "APP", "AAA");
}

/// Layers and alternatives count in one list.
#[test]
fn a_layer_and_an_alternative_count_together() {
    let old: &[Old] = &[
        (23, 61, &[]),
        (23, 253, &[]),
        (23, 329, &[]),
        (23, 291, &[]),
        (23, 367, &[]),
    ];
    as_once(
        &laminate(),
        old,
        &[61, 149, 210, 253, 329, 291, 367],
        "PALPA",
        "",
    );
}

/// A sketch beside the two counts in the same list: a sheet of its own is construction geometry,
/// and the layer's sheet, which it lists too, stays the layer's body and has the layer's place.
#[test]
fn a_layer_an_alternative_and_a_sketch_count_together() {
    let (mut f, own) = laminate_and_shape();
    let [e] = f.sheets();
    let sketch = f.add(format!(
        "CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#329,#{e}),#4)"
    ));
    f.add(format!(
        "(CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP()\
        REPRESENTATION_RELATIONSHIP('','',#{own},#{sketch})SHAPE_REPRESENTATION_RELATIONSHIP())"
    ));
    let old: &[Old] = &[
        (23, 61, &[]),
        (23, 253, &[]),
        (23, 329, &[]),
        (23, 291, &[]),
        (23, 367, &[]),
        (23, e, &[]),
    ];
    let bodies = [61, 149, 210, 253, 329, 291, 367, e];
    let read = as_once(&f, old, &bodies, "PACPAC", "");
    let of = |l: &[scx_step::ImportedBody]| l.iter().any(|b| b.entity == 329);
    assert!(of(&read.layers) && !of(&read.construction) && !of(&read.bodies));
}

/// Each instance has its places.
#[test]
fn two_instances_have_a_place_each() {
    let old: &[Old] = &[
        (27, 141, &[]),
        (152, 65, &[]),
        (152, 103, &[]),
        (153, 65, &[]),
        (153, 103, &[]),
    ];
    as_once(&twice(), old, &[65, 103, 141], "PAPAP", "AA");
}

/// A copy of a shape once had the bodies of the alternative related to it too. Those are in no
/// shape of the part that has the copy, and keep their places beside the layers' bodies.
#[test]
fn a_copied_alternative_keeps_its_old_place() {
    let old: &[Old] = &[(27, 103, &[115]), (27, 65, &[115])];
    as_once(&copied(true, true), old, &[65, 103], "PL", "");
    let old: &[Old] = &[(27, 65, &[115]), (27, 103, &[115])];
    as_once(&copied(false, true), old, &[65, 103], "PL", "PA");
    let old: &[Old] = &[(23, 65, &[]), (23, 103, &[]), (27, 65, &[114])];
    as_once(&copied(false, false), old, &[65, 103], "APP", "");
}

/// `block` is only there to be copied, and its alternative no longer makes it a part. Its places are
/// gone, and no other body has their numbers.
#[test]
fn a_place_of_a_part_that_is_gone_is_no_other_bodys() {
    let old: &[Old] = &[(23, 65, &[]), (23, 103, &[]), (27, 103, &[114])];
    as_once(&copied(true, false), old, &[65, 103], "--P", "");
}

/// Two shapes list one sheet in different units: the old place was of the size the first gives
/// it, and so is the body that has its number.
#[test]
fn the_number_of_a_body_of_two_sizes_is_that_of_the_old_size() {
    for first_is_main in [true, false] {
        let mut f = File::new();
        f.text = f.text.replace(
            "(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1))",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1)",
        );
        let inches = f.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#9,#10,#3))\
             REPRESENTATION_CONTEXT('',''))",
        );
        let (_, part) = f.product("part", "part");
        let [a] = f.sheets();
        let (first, second) = (f.rep(&[a], 4), f.rep(&[a], inches));
        let (main, other) = if first_is_main {
            (first, second)
        } else {
            (second, first)
        };
        f.shape(part, main);
        f.alternative(part, other);
        let lists = if first_is_main {
            ("P", "A")
        } else {
            ("A", "P")
        };
        let read = as_once(&f, &[(part, a, &[])], &[a], lists.0, lists.1);
        let sizes = entries(&read).into_iter().map(|(_, p)| match p.world {
            World::Placed(w) => w.x_axis().length(),
            World::Unplaced(why) => panic!("{why:?}"),
        });
        let sizes: Vec<_> = sizes.collect();
        assert!((sizes[0] - 1.0).abs() < 1e-12 && (sizes[1] - 25.4).abs() < 1e-12);
    }
}

/// The old list held `MAX_PLACED` bodies of all shapes together; each of the two lists has that
/// many now. A body past its end has a number past it too. A body listed by two representations
/// of one shape counted twice for that end.
#[test]
fn the_end_of_the_old_list_moves_no_number() {
    let many = |f: &mut File, n: usize| -> Vec<u64> {
        (0..n)
            .map(|_| f.add("SHELL_BASED_SURFACE_MODEL('',())"))
            .collect()
    };
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let (a, b) = (many(&mut f, 6_000), many(&mut f, 6_000));
    let (simple, main) = (f.rep(&a, 4), f.rep(&b, 4));
    f.shape(part, main);
    f.alternative(part, simple);
    let read = f.imported();
    assert_eq!(read.products.old_places, OldPlaces::Counted(MAX_PLACED));
    let all: Vec<_> = entries(&read)
        .iter()
        .map(|(l, p)| (*l, p.number, p.body))
        .collect();
    let old = a
        .iter()
        .map(|b| ('A', *b))
        .chain(b.iter().map(|b| ('P', *b)));
    let old: Vec<_> = old.enumerate().map(|(n, (l, b))| (l, n, b)).collect();
    assert_eq!(all, old);

    // The second representation of the same bodies: 6,000 and 4,000 of them again, so the list
    // ended before the other part, which is placed now.
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let (_, next) = f.product("next", "part");
    let a = many(&mut f, 6_000);
    let [last] = f.sheets();
    let (one, two, three) = (f.rep(&a, 4), f.rep(&a, 4), f.rep(&[last], 4));
    f.shape(part, one);
    f.same(one, two);
    f.shape(next, three);
    let read = f.imported();
    let tree = &read.products;
    assert_eq!(tree.old_places, OldPlaces::Counted(6_000));
    assert_eq!(tree.placed.len(), 6_001);
    assert_eq!(
        (tree.placed[6_000].number, tree.placed[6_000].body),
        (6_000, last)
    );
    // An alternative of the second part changes nothing in that.
    let mark = f.rep(&[last], 4);
    f.alternative(next, mark);
    let read = f.imported();
    let tree = &read.products;
    assert_eq!(tree.old_places, OldPlaces::Counted(6_000));
    assert_eq!(tree.placed.len(), 6_001);
    let past: Vec<_> = entries(&read)[6_000..].iter().map(|(l, _)| *l).collect();
    assert_eq!(past, ['P', 'A']);
}

/// Where the walk meets its limit of representations, those being walked still have the bodies
/// they list themselves, as in the old list.
#[test]
fn the_bodies_beside_a_loop_of_copies_keep_their_places() {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let [a, b] = f.sheets();
    let simple = f.rep(&[b], 4);
    // Two copies of a shape in itself, of four records each: every level doubles them.
    let own = simple + 9;
    let (one, two) = (f.copy(own), f.copy(own));
    assert_eq!(f.rep(&[one, two], 4), own);
    let copy = f.copy(own);
    let main = f.rep(&[copy, a], 4);
    f.shape(part, main);
    f.alternative(part, simple);
    // The alternative is not walked any more now, so its place is with those only the old list had.
    let old: &[Old] = &[(part, b, &[]), (part, a, &[])];
    let read = as_once(&f, old, &[b, a], "LP", "");
    let limited = |w: &ImportWarning| matches!(w, ImportWarning::AssemblyLeftOut(_));
    assert!(read.report.warnings.iter().any(limited));
}

/// A thousand copies of ten thousand meshes before a body, and no alternative or layer: the walk
/// ends at its limit of items looked at before the body. The old one looked at no meshes and
/// placed it, so its place is counted all the same.
#[test]
fn a_body_behind_too_many_meshes_keeps_its_place() {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let [a] = f.sheets();
    let points = f.add("COORDINATES_LIST('',2,((0.,0.,0.),(1.,0.,0.)))");
    let set = format!("TESSELLATED_CURVE_SET('',#{points},((1,2)))");
    let meshes: Vec<_> = (0..10_000).map(|_| f.add(&set)).collect();
    let source = f.rep(&meshes, 4);
    let o = f.point([0.0; 3]);
    let at = f.add(format!("AXIS2_PLACEMENT_3D('',#{o},$,$)"));
    let map = f.add(format!("REPRESENTATION_MAP(#{at},#{source})"));
    let mut items: Vec<_> = (0..1_001)
        .map(|_| f.add(format!("MAPPED_ITEM('',#{map},#{at})")))
        .collect();
    items.push(a);
    let main = f.rep(&items, 4);
    f.shape(part, main);
    let read = as_once(&f, &[(part, a, &[])], &[a], "L", "");
    assert!(read.products.placed.is_empty());
    let limited = |w: &ImportWarning| matches!(w, ImportWarning::AssemblyLeftOut(_));
    assert!(read.report.warnings.iter().any(limited));
}

/// A copy listed twice in one representation, which the standard forbids, was walked twice: its
/// 6,000 bodies ended the old list before the last one, which is placed now.
#[test]
fn an_item_listed_twice_counts_twice_for_the_end_of_the_old_list() {
    let mut f = File::new();
    let (_, part) = f.product("part", "part");
    let many: Vec<_> = (0..6_000)
        .map(|_| f.add("SHELL_BASED_SURFACE_MODEL('',())"))
        .collect();
    let [last] = f.sheets();
    let source = f.rep(&many, 4);
    let copy = f.copy(source);
    let main = f.rep(&[copy, copy, last], 4);
    f.shape(part, main);
    let read = f.imported();
    let tree = &read.products;
    assert_eq!(tree.old_places, OldPlaces::Counted(6_000));
    assert_eq!(tree.placed.len(), 6_001);
    let p = &tree.placed[6_000];
    assert_eq!((p.number, p.body), (6_000, last));
}

/// Face-based models, which had no place, beside a layer and two alternatives: mapped once, eleven
/// times (past the limit of such models) and 10,000 times, all else keeps its number, that of its
/// placement and of its body, and theirs come after.
#[test]
fn face_based_models_beside_an_alternative_and_a_layer_come_last() {
    const MODELS: usize = 1_000;
    let numbered = |read: &Imported| -> Vec<(char, u64, usize)> {
        let all = entries(read).into_iter();
        all.map(|(list, p)| (list, p.body, p.number)).collect()
    };
    let (plain, _) = laminate_and_shape();
    let was = plain.imported_as_0_8();
    let old = numbered(&was);
    let places = old.len();
    // The numbers have no gap, so what comes after them starts at their count.
    assert_eq!(old.last().unwrap().2, places - 1);
    let bodies = [&was.bodies, &was.layers].map(|l| l.len()).iter().sum();
    for (maps, sheets) in [(1, MODELS), (11, MAX_PLACED), (10_000, MAX_PLACED)] {
        let (mut f, own) = laminate_and_shape();
        // The shell of a surface model is written just before it.
        let shell = f.sheet([5.0, 5.0], 9.0) - 1;
        let model = format!("FACE_BASED_SURFACE_MODEL('',(#{shell}))");
        let models: Vec<u64> = (0..MODELS).map(|_| f.add(&model)).collect();
        let source = f.rep(&models, 4);
        let copies: Vec<u64> = (0..maps).map(|_| f.copy(source)).collect();
        let copies = f.rep(&copies, 4);
        f.same(own, copies);
        let read = f.imported_as_0_8();
        assert_eq!(read.products.old_places, was.products.old_places);
        let now = numbered(&read);
        assert_eq!(now[..places], old, "{maps} maps");
        assert_eq!(now.len(), places + sheets, "{maps} maps");
        for (n, &(list, body, number)) in now.iter().enumerate().skip(places) {
            assert_eq!((list, number), ('P', n), "{maps} maps");
            assert!(models.contains(&body), "{maps} maps");
        }
        for n in 0..bodies {
            let entity = |read: &Imported| read.numbered(n).unwrap().entity;
            assert_eq!(entity(&read), entity(&was), "{maps} maps");
        }
        let first = read.numbered(bodies).unwrap();
        assert_eq!(first.entity, models[0], "{maps} maps");
        assert_eq!(read.numbered(bodies + MODELS), None, "{maps} maps");
        let limit = ImportWarning::BodiesLeftOut { limit: MAX_PLACED };
        assert_eq!(read.report.warnings.contains(&limit), maps > 1);
    }
}
