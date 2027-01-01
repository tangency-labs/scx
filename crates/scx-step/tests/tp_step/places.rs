// Written for solidcorex. Apache-2.0.
//! The numbers of bodies and faces by the file's own lists, and what became of each face listed
//! (PF13036).

use std::collections::{BTreeMap, BTreeSet};

use scx_step::{
    Became, BodyPlacement, FoundFace, Import, ImportedBody, Occurrence, SavedFace, SourceFace,
};

use super::*;

fn app() -> ReadOptions {
    ReadOptions::default()
        .healing()
        .closing_gaps()
        .keeping_refused_as_surfaces()
}

fn imported(ex: &Exchange, opts: &ReadOptions) -> Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, opts, &mut cx).unwrap()
}

/// The faces of a cube of side 2 whose corner of least coordinates is `at`.
fn cube_at(w: &mut W, at: V) -> Vec<u64> {
    let hi = at.map(|x| x + 2.0);
    let none = &mut |_: &mut W, _: f64| Vec::new();
    box_faces(w, at, hi, BoxStyle::default(), none)
}

fn solid(w: &mut W, faces: &[u64]) -> u64 {
    let shell = closed_shell(w, faces);
    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
}

fn model(w: &mut W, shells: &[u64]) -> u64 {
    w.add(format!("SHELL_BASED_SURFACE_MODEL('',({}))", list(shells)))
}

fn entities(bodies: &[ImportedBody]) -> Vec<(u64, usize)> {
    bodies.iter().map(|b| (b.entity, b.number)).collect()
}

/// What the face saved from `b` as `number` is in it.
fn find(b: &Built, number: usize) -> Option<FoundFace> {
    let listed = b.source.listed();
    b.find_face(SavedFace { number, listed })
}

/// The entity of the face of `b` that has the number `number`.
fn entity_at(b: &Built, number: usize) -> u64 {
    let at = numbers(b).into_iter().find(|n| n.1 == number);
    at.unwrap_or_else(|| panic!("{number}")).0
}

/// The report agrees with the numbers: a face that is one has its number, a joined one the lowest
/// of those joined, pieces none of the face's, and no two faces of the body share one.
#[track_caller]
fn agree(b: &Built) -> Vec<SourceFace> {
    let at: Vec<_> = b
        .body
        .faces()
        .map(|f| f.id())
        .zip(b.face_numbers())
        .collect();
    let all: BTreeSet<usize> = at.iter().map(|n| n.1).collect();
    assert_eq!(all.len(), at.len(), "{at:?}");
    let number = |face| at.iter().find(|n| n.0 == face).unwrap().1;
    let report = b.source_faces();
    for f in &report {
        match &f.became {
            Became::Face(face) => assert_eq!(number(*face), f.number),
            Became::Joined { face, numbers } => {
                assert!(numbers.is_sorted() && numbers.contains(&f.number));
                assert_eq!(number(*face), numbers[0]);
            }
            Became::Split(pieces) => {
                assert!(!all.contains(&f.number));
                for &piece in pieces {
                    let of = Some(f.number);
                    let found = find(b, number(piece));
                    assert_eq!(found, Some(FoundFace::Made { face: piece, of }));
                }
            }
            Became::LeftOut => assert!(!all.contains(&f.number)),
            other => panic!("{other:?}"),
        }
        assert_eq!(find(b, f.number), Some(FoundFace::Listed(f.clone())));
    }
    report
}

/// A saved rule is found again by its number, and one no version had is not taken for another.
#[test]
fn a_saved_rule_is_that_rule() {
    for (rule, code) in [(Numbering::V0_8, 1), (Numbering::File, 2)] {
        assert_eq!(
            (rule.code(), Numbering::from_code(code)),
            (code, Some(rule))
        );
    }
    assert_eq!([0, 3].map(Numbering::from_code), [None, None]);
    assert_eq!(ReadOptions::default().numbering, Numbering::File);
}

/// Two surface models, the first of two cubes that share an edge or stand apart, the second of one:
/// the second model's cube has the number 2 and its faces their places whether the first is read as
/// one body, as two, or not at all, so that a pick saved in it is found there and nowhere else. One
/// body of both cubes has the numbers of both, and a face saved in the second cube is no face of the
/// first.
#[test]
fn a_model_read_otherwise_moves_no_body_after_it() {
    let file = |apart: f64, open: bool, spoilt: bool| {
        let mut w = W::default();
        let a = cube_at(&mut w, [0.0; 3]);
        let b = cube_at(&mut w, [2.0 + apart, 2.0 + apart, 0.0]);
        let c = cube_at(&mut w, [40.0, 0.0, 0.0]);
        let first = closed_shell(&mut w, &a);
        let faces = list(if open { &b[..5] } else { &b });
        let kind = if open { "OPEN_SHELL" } else { "CLOSED_SHELL" };
        let second = w.add(format!("{kind}('',({faces}))"));
        let second = if spoilt { first + 100_000 } else { second };
        let one = model(&mut w, &[first, second]);
        let third = closed_shell(&mut w, &c);
        let two = model(&mut w, &[third]);
        (w.file(&[one, two]), one, two, c)
    };
    // The bodies the first model is read as, each by its numbers.
    let cases: [(f64, bool, bool, &[&[usize]]); 4] = [
        (3.0, false, false, &[&[0, 1]]),
        (0.0, false, false, &[&[0, 1]]),
        (3.0, true, false, &[&[0], &[1]]),
        (3.0, false, true, &[]),
    ];
    for (apart, open, spoilt, want) in cases {
        let which = format!("{apart} {open} {spoilt}");
        let (ex, one, two, c) = file(apart, open, spoilt);
        let got = imported(&ex, &ReadOptions::default());
        let of_one: Vec<_> = got.read.bodies.iter().filter(|b| b.entity == one).collect();
        let held: Vec<&[usize]> = of_one.iter().map(|b| b.source.numbers()).collect();
        assert_eq!(held, want, "{which}");
        let last = got.read.numbered(2).unwrap();
        assert_eq!(
            (last.entity, last.source.numbers()),
            (two, &[2][..]),
            "{which}"
        );
        assert_eq!(
            [0, 1, 2, 3].map(|n| got.read.entity_numbered(n)),
            [Some(one), Some(one), Some(two), None]
        );
        assert_eq!(got.read.skipped.len(), usize::from(spoilt), "{which}");
        let b = got.built.iter().find(|b| b.number == 2).unwrap();
        for (place, &face) in c.iter().enumerate() {
            assert_eq!(entity_at(b, place), face, "{which}");
        }
        assert_eq!(agree(b).len(), 6);
        // Saved with both cubes one body, and with each its own.
        let saved = |numbers: &[usize]| -> Vec<Vec<usize>> {
            let found = got.read.holding(numbers).into_iter();
            found.map(|b| b.source.numbers().to_vec()).collect()
        };
        assert_eq!(saved(&[0, 1]), want, "{which}");
        assert_eq!(saved(&[2]), [[2]], "{which}");
        if open {
            let built: Vec<_> = got.built.iter().filter(|b| b.entity == one).collect();
            assert_eq!(built.len(), 2, "{which}");
            assert_eq!(built[0].face_numbers(), [0, 1, 2, 3, 4, 5]);
            assert_eq!(built[1].face_numbers(), [6, 7, 8, 9, 10]);
            assert_eq!(find(built[0], 7), Some(FoundFace::OfAnotherBody));
            assert_eq!(find(built[1], 3), Some(FoundFace::OfAnotherBody));
            assert_eq!(find(built[1], 11), Some(FoundFace::None));
        }
    }
}

/// By the numbers of 0.8.0 the third cube is body 1 where the first two are one body, and body 0
/// where these are not read: what the file's lists cure.
#[test]
fn the_numbers_of_0_8_are_kept_for_those_saved() {
    let old = ReadOptions::default().numbering_by(Numbering::V0_8);
    let mut w = W::default();
    let cubes = [0.0, 10.0, 40.0].map(|x| cube_at(&mut w, [x, 0.0, 0.0]));
    let shells = cubes.map(|c| closed_shell(&mut w, &c));
    let one = model(&mut w, &shells[..2]);
    let bad = model(&mut w, &[shells[0], 100_000]);
    let two = model(&mut w, &shells[2..]);
    let ex = w.file(&[one, bad, two]);
    let got = imported(&ex, &old);
    assert_eq!(entities(&got.read.bodies), [(one, 0), (two, 1)]);
    assert_eq!(got.read.numbered(1).unwrap().source.numbers(), [1]);
    assert_eq!(got.read.entity_numbered(1), None);
    let b = &got.built[1];
    assert_eq!(b.source.numbering(), Numbering::V0_8);
    assert_eq!((b.source_faces(), find(b, 0)), (Vec::new(), None));
    let got = imported(&ex, &ReadOptions::default());
    assert_eq!(entities(&got.read.bodies), [(one, 0), (two, 4)]);
}

/// The bodies of a file count in the order the representations list them, whatever their kind and
/// whether they read: a block and a face-based model between two solids move neither, a solid
/// without its shell leaves its number unused, and a body that does not build has one.
#[test]
fn a_body_that_is_not_read_leaves_its_number_unused() {
    let file = |spoilt: bool| {
        let mut w = W::default();
        let a = cube_at(&mut w, [0.0; 3]);
        let b = cube_at(&mut w, [10.0, 0.0, 0.0]);
        let c = cube_at(&mut w, [20.0, 0.0, 0.0]);
        let d = cube_at(&mut w, [30.0, 0.0, 0.0]);
        let first = solid(&mut w, &a);
        let sets =
            [&b[..2], &b[3..4]].map(|f| w.add(format!("CONNECTED_FACE_SET('',({}))", list(f))));
        let faces = w.add(format!("FACE_BASED_SURFACE_MODEL('',({}))", list(&sets)));
        let at = w.axis([50.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let block = w.add(format!("BLOCK('',#{at},1.,2.,3.)"));
        let shell = if spoilt {
            100_000
        } else {
            closed_shell(&mut w, &c)
        };
        let middle = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        // Five sides of a cube do not close.
        let gaping = solid(&mut w, &d[..5]);
        let last = solid(&mut w, &d);
        let items = [first, faces, block, middle, gaping, last];
        (w.file(&items), items)
    };
    for spoilt in [false, true] {
        let (ex, [first, faces, block, middle, gaping, last]) = file(spoilt);
        let got = imported(&ex, &ReadOptions::default());
        let mut want = vec![
            (first, 0),
            (faces, 1),
            (block, 3),
            (middle, 4),
            (gaping, 5),
            (last, 6),
        ];
        if spoilt {
            want.remove(3);
        }
        assert_eq!(entities(&got.read.bodies), want, "{spoilt}");
        assert_eq!(got.read.entity_numbered(4), Some(middle));
        assert_eq!(got.read.numbered(4).is_none(), spoilt);
        assert_eq!(got.read.numbered(1).unwrap().source.numbers(), [1, 2]);
        assert_eq!(got.unbuilt_numbers(), [5], "{spoilt}");
        // The block has no lists: its faces are numbered as they come, and nothing is said of them.
        let b = got.built.iter().find(|b| b.number == 3).unwrap();
        assert_eq!(b.face_numbers(), [0, 1, 2, 3, 4, 5]);
        assert_eq!((b.source.listed(), b.source_faces()), (0, Vec::new()));
        assert_eq!(
            find(b, 2).map(|f| matches!(f, FoundFace::Made { of: None, .. })),
            Some(true)
        );
        assert_eq!(find(b, 6), Some(FoundFace::None));
    }
}

/// A body of several types was numbered by its first alone, with one number, or with none where that is
/// no body's. The bodies after it keep theirs, and what it needs more comes after them all: no two of
/// the bodies of one model share a number.
#[test]
fn a_body_of_several_types_moves_no_other() {
    let mut w = W::default();
    let cubes = [0.0, 10.0, 20.0, 30.0, 40.0].map(|x| cube_at(&mut w, [x, 0.0, 0.0]));
    let first = solid(&mut w, &cubes[0]);
    let closed = closed_shell(&mut w, &cubes[1]);
    let open = w.add(format!("OPEN_SHELL('',({}))", list(&cubes[2][..5])));
    let several = w.add(format!(
        "(GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') \
         SHELL_BASED_SURFACE_MODEL((#{closed},#{open})))"
    ));
    let sets = [&cubes[3][..2], &cubes[3][3..4]]
        .map(|f| w.add(format!("CONNECTED_FACE_SET('',({}))", list(f))));
    let faces = w.add(format!(
        "(FACE_BASED_SURFACE_MODEL(({})) GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM(''))",
        list(&sets)
    ));
    let last = solid(&mut w, &cubes[4]);
    let ex = w.file(&[first, several, faces, last]);
    let got = imported(&ex, &ReadOptions::default());
    assert!(got.read.skipped.is_empty(), "{:?}", got.read.skipped);
    let bodies = got.read.bodies.iter();
    let numbers: Vec<_> = bodies.map(|b| (b.entity, b.source.numbers())).collect();
    let want: [(u64, &[usize]); 5] = [
        (first, &[0]),
        (last, &[2]),
        (several, &[3]),
        (several, &[4]),
        (faces, &[5, 6]),
    ];
    assert_eq!(numbers, want);
}

/// A face that does not read leaves its number unused in the sheet of the others, wherever it is
/// listed, so that reading it one day moves none: each other face has the number it has where that
/// one reads.
#[test]
fn a_face_read_one_day_moves_no_other() {
    for place in 0..6 {
        let file = |spoilt: bool| {
            let mut w = W::default();
            let mut faces = cube_at(&mut w, [0.0; 3]);
            if spoilt {
                faces[place] = w.add("ADVANCED_FACE('',(),$,.T.)");
            }
            let s = solid(&mut w, &faces);
            (w.file(&[s]), faces)
        };
        let (ex, faces) = file(false);
        let whole = open(&ex, &app());
        let all: Vec<_> = faces.iter().copied().zip(0..).collect();
        assert_eq!(numbers(&whole), all);
        assert!(
            agree(&whole)
                .iter()
                .all(|f| matches!(f.became, Became::Face(_)))
        );
        let (ex, _) = file(true);
        let left = open(&ex, &app());
        assert_eq!(left.kind, SolidOrSheet::Sheet);
        let mut want = all;
        want.remove(place);
        assert_eq!(numbers(&left), want, "{place}");
        let report = agree(&left);
        assert_eq!(report.len(), 6);
        for f in report {
            assert_eq!(f.became == Became::LeftOut, f.number == place, "{place}");
        }
    }
}

/// A face listed again has two places. The sheet has it once, and both numbers are that face.
#[test]
fn a_face_listed_again_is_one_face_with_two_numbers() {
    for (first, again) in [(0, 2), (1, 6), (5, 6)] {
        let mut w = W::default();
        let mut faces = cube_at(&mut w, [0.0; 3]);
        let twin = w.add(format!("ORIENTED_FACE('',*,#{},.F.)", faces[first]));
        faces.insert(again, twin);
        let s = solid(&mut w, &faces);
        let b = open(&w.file(&[s]), &app());
        assert_eq!(b.kind, SolidOrSheet::Sheet, "{first} {again}");
        let want: Vec<usize> = (0..7).filter(|n| *n != again).collect();
        assert_eq!(b.face_numbers(), want, "{first} {again}");
        let report = agree(&b);
        for one in [first, again] {
            let Became::Joined { numbers, .. } = &report[one].became else {
                panic!("{:?}", report[one]);
            };
            assert_eq!(**numbers, [first, again], "{first} {again}");
        }
    }
}

/// A turned tube (outside radius 10, bore 3, z 0 to 20) with a groove outside (radius 8) and one
/// in the bore (radius 5), both over z 8 to 12. The two lands outside are one face where `one[0]`,
/// those of the bore where `one[1]`. These faces are listed first.
fn grooved_tube(one: [bool; 2]) -> Exchange {
    let mut w = W::default();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let zs = [0.0, 8.0, 12.0, 20.0];
    let mut faces = Vec::new();
    let mut rest = Vec::new();
    let mut lands = Vec::new();
    for (k, (land, floor)) in [(10.0, 8.0), (3.0, 5.0)].into_iter().enumerate() {
        let out = k == 0;
        let e = zs.map(|z| ring_about_z(&mut w, land, z, x));
        let g = [8.0, 12.0].map(|z| ring_about_z(&mut w, floor, z, x));
        let wall = |w: &mut W, r: f64, pairs: &[(u64, u64)]| {
            let a = w.axis([0.0; 3], up, x);
            let s = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
            let mut bounds = Vec::new();
            for &(lo, hi) in pairs {
                for (edge, way) in [(lo, out), (hi, !out)] {
                    let o = w.oe(edge, way);
                    bounds.push(w.bound(&[o], false, true));
                }
            }
            w.face(&bounds, s, out)
        };
        let pairs = [(e[0], e[1]), (e[2], e[3])];
        if one[k] {
            faces.push(wall(&mut w, land, &pairs));
        } else {
            faces.extend(pairs.map(|p| wall(&mut w, land, &[p])));
        }
        rest.push(wall(&mut w, floor, &[(g[0], g[1])]));
        // The groove's sides: that at z 8 faces up, that at z 12 down.
        for (z, land, floor, upward) in [(8.0, e[1], g[0], true), (12.0, e[2], g[1], false)] {
            let s = w.plane([0.0, 0.0, z], up, x);
            let (outer, inner) = if out { (land, floor) } else { (floor, land) };
            let (o, i) = (w.oe(outer, upward), w.oe(inner, !upward));
            let bounds = [w.bound(&[o], true, true), w.bound(&[i], false, true)];
            rest.push(w.face(&bounds, s, upward));
        }
        lands.push(e);
    }
    for (z, at, upward) in [(0.0, 0, false), (20.0, 3, true)] {
        let s = w.plane([0.0, 0.0, z], up, x);
        let (o, i) = (w.oe(lands[0][at], upward), w.oe(lands[1][at], !upward));
        let bounds = [w.bound(&[o], true, true), w.bound(&[i], false, true)];
        rest.push(w.face(&bounds, s, upward));
    }
    faces.extend(rest);
    let s = solid(&mut w, &faces);
    w.file_in(&[s], 1e-6, false)
}

/// Each of two faces is split in two. The pieces are numbered past the last face the file lists,
/// those of each face by that face's place alone, and a pick of a split face names both.
#[test]
fn the_pieces_of_a_split_face_do_not_move_those_of_another() {
    for one in [[false, false], [true, false], [false, true], [true, true]] {
        let b = built(&grooved_tube(one));
        near(vol(&b), PI * (91.0 * 16.0 + 39.0 * 4.0));
        assert_eq!(b.body.faces().len(), 12, "{one:?}");
        let listed = b.source.listed();
        assert_eq!(listed, 12 - one.iter().filter(|o| **o).count());
        // The places of the faces of two lands.
        let bore = if one[0] { 1 } else { 2 };
        let split = [(one[0], 0), (one[1], bore)];
        let split: Vec<usize> = split.iter().filter(|s| s.0).map(|s| s.1).collect();
        let mut want: Vec<usize> = (0..listed).filter(|n| !split.contains(n)).collect();
        for of in &split {
            want.extend([of + (listed + 1), of + 3 * (listed + 1)]);
        }
        let mut got = b.face_numbers();
        got.sort_unstable();
        want.sort_unstable();
        assert_eq!(got, want, "{one:?}");
        for f in agree(&b) {
            match f.became {
                Became::Split(pieces) => {
                    assert_eq!(pieces.len(), 2, "{one:?}");
                    assert!(split.contains(&f.number), "{one:?}");
                }
                Became::Face(_) => assert!(!split.contains(&f.number), "{one:?}"),
                other => panic!("{one:?} {other:?}"),
            }
        }
        // A third piece of the first face is none it was cut into.
        let third = 5 * (listed + 1);
        assert_eq!(find(&b, third), Some(FoundFace::NotMade { of: 0 }));
    }
}

/// The walls built again beside a floor are numbered by the floor's place, past the last face the
/// file lists, and no pieces of it: the floor is still one face with its own number.
#[test]
fn walls_built_again_are_no_pieces_of_their_floor() {
    let b = built(&flat_without_end_walls(1.5));
    assert_eq!(walls_rebuilt(&b), 2);
    assert_eq!(b.source.listed(), 4);
    let mut got = b.face_numbers();
    got.sort_unstable();
    assert_eq!(got, [0, 1, 2, 3, 3 + 2 * 5, 3 + 4 * 5]);
    let report = agree(&b);
    assert!(
        report.iter().all(|f| matches!(f.became, Became::Face(_))),
        "{report:?}"
    );
    for number in [13, 23] {
        let found = find(&b, number);
        assert!(
            matches!(found, Some(FoundFace::Made { of: Some(3), .. })),
            "{found:?}"
        );
    }
}

/// The faces of a solid's voids count on from its outer shell's, also through a shell listed
/// turned.
#[test]
fn the_faces_of_a_void_count_on_from_the_outer_shell() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let inner = cube_at(&mut w, [4.0; 3]);
    let (o, i) = (closed_shell(&mut w, &outer), closed_shell(&mut w, &inner));
    let turned = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{i},.F.)"));
    let s = w.add(format!("BREP_WITH_VOIDS('',#{o},(#{turned}))"));
    let b = built(&w.file(&[s]));
    near(vol(&b), 992.0);
    let all: Vec<_> = outer.into_iter().chain(inner).zip(0..).collect();
    let mut got = numbers(&b);
    got.sort_unstable_by_key(|n| n.1);
    assert_eq!(got, all);
    assert_eq!(agree(&b).len(), 12);
}

/// A piece's number is counted from the faces the file lists. In a changed file that lists more it
/// is the place of an ordinary face, and is said to be no number of that file; so is every other
/// saved there. Saved and found in one file, each face is itself.
#[test]
fn a_number_saved_among_other_faces_is_not_compared() {
    let small = built(&grooved_shaft_lands_in_one_face());
    let large = built(&grooved_tube([false, false]));
    assert_eq!([small.source.listed(), large.source.listed()], [6, 12]);
    let mut pieces = 0;
    for face in small.body.faces() {
        let saved = small.saved_face(face.id()).unwrap();
        match small.find_face(saved).unwrap() {
            FoundFace::Listed(f) => assert_eq!(f.became, Became::Face(face.id())),
            FoundFace::Made { face: made, of } => {
                assert_eq!((made, of), (face.id(), Some(5)));
                pieces += 1;
            }
            other => panic!("{other:?}"),
        }
        let there = large.find_face(saved);
        assert_eq!(there, Some(FoundFace::NotComparable { listed: 12 }));
    }
    assert_eq!(pieces, 2);
    // The solid of another body: no face of this one.
    let gone = small.body.faces().map(|f| f.id().raw()).max().unwrap() + 1;
    assert_eq!(small.saved_face(scx_brep::FaceId::from_raw(gone)), None);
}

/// A product with the shape representation `rep`: its definition.
fn product(w: &mut W, rep: u64) -> (u64, u64) {
    let app = w.add("APPLICATION_CONTEXT('')");
    let ctx = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let product = w.add("PRODUCT('p','p','',())");
    let formation = w.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
    let pd = w.add(format!(
        "PRODUCT_DEFINITION('design','',#{formation},#{ctx})"
    ));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    (pd, rep)
}

/// `child` used in `parent`, moved by `x`: the occurrence.
fn used(w: &mut W, child: (u64, u64), parent: (u64, u64), x: f64) -> u64 {
    let (z, u) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (from, to) = (w.axis([0.0; 3], z, u), w.axis([x, 0.0, 0.0], z, u));
    let by = w.add(format!(
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{},#{},$)",
        parent.0, child.0
    ));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{by})"));
    let t = w.add(format!("ITEM_DEFINED_TRANSFORMATION('','',#{from},#{to})"));
    let r = w.add(format!(
        "(REPRESENTATION_RELATIONSHIP('','',#{},#{})\
         REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{t})\
         SHAPE_REPRESENTATION_RELATIONSHIP())",
        child.1, parent.1
    ));
    w.add(format!(
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{r},#{pds})"
    ));
    by
}

/// Where along x the placements of the body `number` are, each with its way there.
fn along(got: &Import, number: usize) -> Vec<(Occurrence, f64)> {
    let all = got.read.placements(number).into_iter();
    let all = all.map(|(way, p)| {
        let at = p.world.placed().unwrap().translation_part();
        assert_eq!(got.read.products.occurrence(p), Some(way.clone()));
        (way, at.x)
    });
    all.collect()
}

/// A part placed three times in an assembly, one placed twice in a sub-assembly that is itself
/// placed twice, and the same by mapped items: each body is read once with one number, and each
/// placement has a way of its own, the same whether a body listed before it reads or not.
#[test]
fn each_placement_of_a_body_has_a_way_of_its_own() {
    let shape = |w: &mut W, items: &[u64]| w.rep(items, 1e-7, false);
    let frame = |w: &mut W, x: f64| w.axis([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for spoilt in [false, true] {
        // The first part's shape lists a solid that may not read before the one looked at.
        let bodies = |w: &mut W| {
            let first = cube_at(w, [0.0, 5.0, 0.0]);
            let shell = if spoilt {
                900_000
            } else {
                closed_shell(w, &first)
            };
            let first = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            let second = cube_at(w, [0.0; 3]);
            [first, solid(w, &second)]
        };

        let mut w = W::default();
        let items = bodies(&mut w);
        let rep = shape(&mut w, &items);
        let part = product(&mut w, rep);
        let own = frame(&mut w, 0.0);
        let rep = shape(&mut w, &[own]);
        let top = product(&mut w, rep);
        let by = [30.0, 10.0, 20.0].map(|x| used(&mut w, part, top, x));
        let got = imported(&exchange(&w.s), &ReadOptions::default());
        assert_eq!(got.read.bodies.len(), 2 - usize::from(spoilt));
        assert_eq!(got.read.numbered(1).unwrap().entity, items[1]);
        let way = |uses: &[u64]| Occurrence {
            root: top.0,
            uses: uses.to_vec(),
            mapped_by: Vec::new(),
        };
        let want = [(by[0], 30.0), (by[1], 10.0), (by[2], 20.0)];
        assert_eq!(
            along(&got, 1),
            want.map(|(by, x)| (way(&[by]), x)),
            "{spoilt}"
        );
        // One that isn't read is placed as well.
        assert_eq!(along(&got, 0), {
            let want = [(by[0], 30.0), (by[1], 10.0), (by[2], 20.0)];
            want.map(|(by, x)| (way(&[by]), x))
        });
        assert_eq!(got.read.numbered(0).is_none(), spoilt);
        assert_eq!(all(&got).len(), 6);

        let mut w = W::default();
        let items = bodies(&mut w);
        let rep = shape(&mut w, &items);
        let part = product(&mut w, rep);
        let own = frame(&mut w, 0.0);
        let rep = shape(&mut w, &[own]);
        let sub = product(&mut w, rep);
        let rep = shape(&mut w, &[own]);
        let top = product(&mut w, rep);
        let inner = [1.0, 2.0].map(|x| used(&mut w, part, sub, x));
        let outer = [200.0, 100.0].map(|x| used(&mut w, sub, top, x));
        let got = imported(&exchange(&w.s), &ReadOptions::default());
        let way = |uses: &[u64]| Occurrence {
            root: top.0,
            uses: uses.to_vec(),
            mapped_by: Vec::new(),
        };
        let want = [
            (way(&[outer[0], inner[0]]), 201.0),
            (way(&[outer[0], inner[1]]), 202.0),
            (way(&[outer[1], inner[0]]), 101.0),
            (way(&[outer[1], inner[1]]), 102.0),
        ];
        assert_eq!(along(&got, 1), want, "{spoilt}");
        assert_eq!(all(&got).len(), 8);

        let mut w = W::default();
        let items = bodies(&mut w);
        let origin = frame(&mut w, 0.0);
        let inner = shape(&mut w, &items);
        let copies = |w: &mut W, rep: u64, xs: [f64; 2]| {
            let map = w.add(format!("REPRESENTATION_MAP(#{origin},#{rep})"));
            xs.map(|x| {
                let to = frame(w, x);
                w.add(format!("MAPPED_ITEM('',#{map},#{to})"))
            })
        };
        let twice = copies(&mut w, inner, [1.0, 2.0]);
        let middle = shape(&mut w, &twice);
        let again = copies(&mut w, middle, [200.0, 100.0]);
        let rep = shape(&mut w, &again);
        let top = product(&mut w, rep);
        let got = imported(&exchange(&w.s), &ReadOptions::default());
        let way = |a: usize, b: usize| Occurrence {
            root: top.0,
            uses: Vec::new(),
            mapped_by: vec![again[a], twice[b]],
        };
        let want = [
            (way(0, 0), 201.0),
            (way(0, 1), 202.0),
            (way(1, 0), 101.0),
            (way(1, 1), 102.0),
        ];
        assert_eq!(along(&got, 1), want, "{spoilt}");
        assert_eq!(all(&got).len(), 8);
    }
}

/// Every placement of the file, after it is seen that no two have one key, that they come in the
/// order of the keys, that each body read and each number is there, and that those of one number
/// are what it alone is asked for.
#[track_caller]
fn all(got: &Import) -> Vec<BodyPlacement<'_>> {
    let list: Vec<_> = got.read.all_placements().collect();
    let key = |b: &BodyPlacement<'_>| {
        let unnumbered = b.number().is_none().then_some(b.entity);
        (unnumbered, b.number(), b.occurrence.clone())
    };
    let keys: Vec<_> = list.iter().map(key).collect();
    assert!(keys.windows(2).all(|k| k[0] < k[1]), "{keys:?}");
    let read = &got.read;
    let bodies = (read.bodies.iter())
        .chain(&read.layers)
        .chain(&read.construction);
    for b in bodies {
        let mut rows = list.iter().filter(|p| p.number() == Some(b.number));
        assert!(rows.all(|p| p.body == Some(b) && p.entity == b.entity));
        assert!(list.iter().any(|p| p.body == Some(b)));
    }
    for p in &read.products.placed {
        let here = |b: &&BodyPlacement<'_>| b.placed.is_some_and(|q| std::ptr::eq(p, q));
        assert!(list.iter().any(|b| here(&b)), "{p:?}");
    }
    let numbers: BTreeSet<usize> = list.iter().flat_map(|b| b.numbers()).copied().collect();
    assert!(numbers.iter().copied().eq(0..numbers.len()), "{numbers:?}");
    for n in numbers {
        let one = read.placements(n);
        let of = |b: &&BodyPlacement<'_>| b.numbers().contains(&n);
        for b in list.iter().filter(of) {
            assert_eq!(b.placed.is_some(), b.occurrence.is_some());
            let known = |o: &Occurrence| one.iter().any(|(way, _)| way == o);
            assert!(b.occurrence.as_ref().is_none_or(known));
        }
        let ways: BTreeSet<_> = one.iter().map(|(way, _)| way).collect();
        assert_eq!(ways.len(), one.len());
    }
    list
}

/// A mapped item its representation lists twice is one placement, and so is a solid listed by two
/// representations of one shape, whether each names the part itself or one is related to the other.
/// So a number and an occurrence name one placement.
#[test]
fn a_body_listed_twice_in_a_shape_is_placed_once() {
    let rules = [Numbering::File, Numbering::V0_8].map(|r| ReadOptions::default().numbering_by(r));
    let frame = |w: &mut W, x: f64| w.axis([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);

    let mut w = W::default();
    let cube = cube_at(&mut w, [0.0; 3]);
    let cube = solid(&mut w, &cube);
    let inner = w.rep(&[cube], 1e-7, false);
    let origin = frame(&mut w, 0.0);
    let map = w.add(format!("REPRESENTATION_MAP(#{origin},#{inner})"));
    let items = [5.0, 7.0].map(|x| {
        let to = frame(&mut w, x);
        w.add(format!("MAPPED_ITEM('',#{map},#{to})"))
    });
    let rep = w.rep(&[items[1], items[0], items[1]], 1e-7, false);
    let top = product(&mut w, rep);
    let ex = exchange(&w.s);
    for opts in &rules {
        let got = imported(&ex, opts);
        assert_eq!(got.read.products.placed.len(), 2);
        let way = |item: u64| Occurrence {
            root: top.0,
            uses: Vec::new(),
            mapped_by: vec![item],
        };
        let want = [(way(items[0]), 5.0), (way(items[1]), 7.0)];
        assert_eq!(along(&got, 0), want);
        assert_eq!(all(&got).len(), 2);
    }

    for related in [false, true] {
        let mut w = W::default();
        let cube = cube_at(&mut w, [0.0; 3]);
        let cube = solid(&mut w, &cube);
        let [a, b] = [0; 2].map(|_| w.rep(&[cube], 1e-7, false));
        let top = product(&mut w, a);
        if related {
            w.add(format!(
                "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{a},#{b})"
            ));
        } else {
            let of = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{})", top.0));
            w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{of},#{b})"));
        }
        let ex = exchange(&w.s);
        for opts in &rules {
            let got = imported(&ex, opts);
            assert_eq!(got.read.products.placed.len(), 1, "{related}");
            let way = Occurrence {
                root: top.0,
                uses: Vec::new(),
                mapped_by: Vec::new(),
            };
            assert_eq!(along(&got, 0), [(way, 0.0)], "{related}");
            assert_eq!(all(&got).len(), 1, "{related}");
        }
    }
}

/// One list has every body of the file: a surface model placed twice, whether it is read as two
/// bodies, as one or not at all, and a solid in a representation no product has, which has a number
/// and no way to it. By the rule of 0.8.0 a model that is not read has no number and comes last.
#[test]
fn every_body_is_in_the_list_of_all_placements() {
    let file = |open: bool, spoilt: bool| {
        let mut w = W::default();
        let cubes = [0.0, 10.0, 40.0, 60.0].map(|x| cube_at(&mut w, [x, 0.0, 0.0]));
        let loose = solid(&mut w, &cubes[2]);
        w.rep(&[loose], 1e-7, false);
        let first = closed_shell(&mut w, &cubes[0]);
        let faces = list(if open { &cubes[1][..5] } else { &cubes[1] });
        let kind = if open { "OPEN_SHELL" } else { "CLOSED_SHELL" };
        let second = w.add(format!("{kind}('',({faces}))"));
        let second = if spoilt { 900_000 } else { second };
        let two = model(&mut w, &[first, second]);
        let last = solid(&mut w, &cubes[3]);
        let rep = w.rep(&[two, last], 1e-7, false);
        let part = product(&mut w, rep);
        let own = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let rep = w.rep(&[own], 1e-7, false);
        let top = product(&mut w, rep);
        let by = [100.0, 200.0].map(|x| used(&mut w, part, top, x));
        (exchange(&w.s), [loose, two, last], top.0, by)
    };
    // The bodies of the model, each by its numbers; whether they were read.
    let cases: [(bool, bool, &[&[usize]]); 3] = [
        (true, false, &[&[1], &[2]]),
        (false, false, &[&[1, 2]]),
        (false, true, &[&[1, 2]]),
    ];
    for (open, spoilt, of_model) in cases {
        let which = format!("{open} {spoilt}");
        let (ex, [loose, two, last], root, by) = file(open, spoilt);
        let mut want: Vec<(&[usize], u64, bool, Option<u64>)> = vec![(&[0], loose, true, None)];
        for numbers in of_model {
            want.extend(by.map(|by| (*numbers, two, !spoilt, Some(by))));
        }
        want.extend(by.map(|by| (&[3][..], last, true, Some(by))));
        let got = imported(&ex, &ReadOptions::default());
        let list = all(&got);
        let have: Vec<_> = (list.iter())
            .map(|b| {
                let by = b.occurrence.as_ref().map(|o| {
                    assert_eq!((o.root, o.mapped_by.len()), (root, 0), "{which}");
                    assert_eq!(o.uses.len(), 1);
                    o.uses[0]
                });
                (b.numbers(), b.entity, b.body.is_some(), by)
            })
            .collect();
        assert_eq!(have, want, "{which}");

        let old = ReadOptions::default().numbering_by(Numbering::V0_8);
        let got = imported(&ex, &old);
        let list = all(&got);
        assert_eq!(list.len(), want.len(), "{which}");
        for b in &list {
            let ways = b.occurrence.as_ref().map(|o| (o.root, &o.uses));
            if b.entity == loose {
                assert!(ways.is_none(), "{which}");
            } else {
                assert!(ways.is_some_and(|w| w.0 == root && w.1.len() == 1));
            }
            assert_eq!(b.number().is_none(), spoilt && b.entity == two, "{which}");
        }
        let end = &list[list.len() - 1];
        assert_eq!(end.entity == two, spoilt, "{which}");
    }
}

/// The cube of side 2 with the corner at (2, 2, 2) cut off by a triangle whose corners are `cut`
/// from it, listed at `place`, and its three `VERTEX_POINT`s `off` away from where the edges meet.
fn cube_with_a_cut_corner(cut: f64, off: V, place: usize, unc: f64) -> (Exchange, Vec<u64>) {
    let mut w = W::default();
    let mut points: Vec<V> = (0..7)
        .map(|k: usize| [k & 1, k >> 1 & 1, k >> 2].map(|c| 2.0 * c as f64))
        .collect();
    // 7, 8 and 9: from the corner back along x, y and z.
    for axis in 0..3 {
        let mut p = [2.0; 3];
        p[axis] -= cut;
        points.push(p);
    }
    let vs: Vec<(u64, V)> = (points.iter().enumerate())
        .map(|(k, &p)| {
            let at = if k < 7 {
                p
            } else {
                [p[0] + off[0], p[1] + off[1], p[2] + off[2]]
            };
            (w.vertex(at), p)
        })
        .collect();
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let r = 0.5_f64.sqrt();
    let third = 3.0_f64.sqrt().recip();
    let mut sides = vec![
        (vec![0, 2, 3, 1], neg(z), x),
        (vec![4, 5, 8, 7, 6], z, x),
        (vec![0, 1, 5, 4], neg(y), x),
        (vec![2, 6, 7, 9, 3], y, x),
        (vec![0, 4, 6, 2], neg(x), y),
        (vec![1, 3, 9, 8, 5], x, y),
    ];
    sides.insert(place, (vec![7, 8, 9], [third; 3], [r, -r, 0.0]));
    let mut edges: BTreeMap<(usize, usize), u64> = BTreeMap::new();
    let mut faces = Vec::new();
    for (corners, n, x) in &sides {
        let mut uses = Vec::new();
        for (k, &a) in corners.iter().enumerate() {
            let b = corners[(k + 1) % corners.len()];
            let (lo, hi) = (a.min(b), a.max(b));
            let e = *(edges.entry((lo, hi))).or_insert_with(|| w.line_edge(vs[lo], vs[hi], true));
            uses.push(w.oe(e, a == lo));
        }
        let bound = w.bound(&uses, true, true);
        let plane = w.plane(points[corners[0]], *n, *x);
        faces.push(w.face(&[bound], plane, true));
    }
    let s = solid(&mut w, &faces);
    (w.file_in(&[s], unc, false), faces)
}

/// The cube's cut corner is a face smaller than the accuracy its corners are written with: the
/// import's own heal takes it out. It is reported as left out, wherever it is listed, its number is
/// unused, the three faces the heal moved to the corner say so, and each other face keeps its
/// number. Without the heal it is a face.
#[test]
fn a_face_the_heal_takes_out_leaves_its_number_unused() {
    let cut = 1e-5;
    for place in [0, 3, 6] {
        let (ex, faces) = cube_with_a_cut_corner(cut, [cut; 3], place, 1e-7);
        let all: Vec<_> = faces.iter().copied().zip(0..).collect();
        let b = open(&ex, &ReadOptions::default().closing_gaps());
        assert_eq!(b.findings.list.len(), 3, "{:?}", b.findings.list);
        assert_eq!(numbers(&b), all);
        assert!(agree(&b).iter().all(|f| !f.healed));

        let b = open(&ex, &app());
        let healed = |n: &Note| {
            matches!(
                n,
                Note::Healed {
                    before: 3,
                    after: 0
                }
            )
        };
        assert!(b.notes.iter().any(healed), "{:?}", b.notes);
        // The corner is put half of `cut` outside each of its three sides of area 4.
        let v = vol(&b);
        assert!((v - 8.0).abs() <= 3.0 * 4.0 * 0.5 * cut, "{v}");
        assert_eq!(counts(&b), [2, 2, 6, 12, 8]);
        let mut want = all.clone();
        want.remove(place);
        assert_eq!(numbers(&b), want, "{place}");
        // The faces at the corner (2, 2, 2) are the second, fourth and sixth of the cube's.
        let at_corner = [1, 3, 5].map(|n| n + usize::from(n >= place));
        for f in agree(&b) {
            assert_eq!(f.became == Became::LeftOut, f.number == place, "{f:?}");
            let moved = f.number == place || at_corner.contains(&f.number);
            assert_eq!(f.healed, moved, "{place} {f:?}");
        }
        let numbered = b.face_numbers();
        for (face, number) in b.body.faces().zip(numbered) {
            let saved = b.saved_face(face.id()).unwrap();
            assert_eq!((saved.number, saved.listed), (number, 7));
        }
        let old = open(&ex, &app().numbering_by(Numbering::V0_8));
        assert_eq!(old.face_numbers(), [0, 1, 2, 3, 4, 5]);
    }
}
