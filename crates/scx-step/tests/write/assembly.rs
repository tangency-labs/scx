// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Notes, symbols and general tolerances in an assembly: each part has its own.

use super::pmi::{named, on, one, plane, tol};
use super::*;
use scx_step::pmi::symbol::{
    Designator, Extent, Process, SurfaceTexture, Weld, Zone as SymbolZone,
};
use scx_step::pmi::{
    Allowed, Applies, Cell, Datum, FileItem, General, Item, Note, NoteOn, On, Pmi, Record, Symbol,
    ToleranceKind, Zone, check_unspecified, on_bodies, read as read_pmi,
};

/// Two parts of the same block, so that nothing but the file's structure tells their faces
/// apart, with a datum `A` each and different notes, a symbol and general tolerances of every
/// form; the first is placed twice, once turned. Each part gets its own back, once: on its own
/// file entities, on its own body, and again when that is written.
#[test]
fn each_part_of_an_assembly_gets_its_own_notes_symbols_and_general_tolerances_back() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = |axis: usize, at: f64| on(0, Item::Face(plane(&b, axis, at)));
    let (bottom, top, side) = (face(2, 0.0), face(2, 10.0), face(0, 40.0));
    let mut all: Vec<On> = b.faces().map(|f| on(0, Item::Face(f.id()))).collect();
    all.sort();
    let frame = |kind, name: &str, by: f64, datum: bool, items: Vec<On>| {
        let datums = if datum {
            vec![one("A", None).into()]
        } else {
            vec![]
        };
        tol(kind, name, by, Zone::Width, None, datums, items)
    };
    let rough = Symbol::Surface(SurfaceTexture {
        designator: Some(Designator {
            process: Process::RemovalRequired,
            extent: Extent::There,
        }),
        zones: ["", "", "TURN", "0.8 / Ra 1.6"]
            .map(SymbolZone::new)
            .to_vec(),
    });
    let weld = Symbol::Weld(Weld {
        stated: true,
        field: true,
        zones: ["", "", "a4 ◺"].map(SymbolZone::new).to_vec(),
        ..Weld::default()
    });
    let first = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![bottom.clone()],
        }],
        tolerances: vec![frame(
            ToleranceKind::Flatness,
            "F1",
            0.05,
            false,
            vec![bottom.clone()],
        )],
        notes: vec![
            Note::new("FIRST PART\nDEBURR ALL EDGES", NoteOn::Part),
            Note::new("SAME TEXT", NoteOn::Items(vec![top.clone()])),
            Note::new("ON THE DATUM", NoteOn::Record(Record::Datum(0))),
            Note::of_symbol(&rough, NoteOn::Items(vec![side.clone()])).unwrap(),
        ],
        general: vec![General::new("ISO 22081", "0.5")],
        overall: vec![frame(
            ToleranceKind::SurfaceProfile,
            "G1",
            1.5,
            true,
            vec![],
        )],
        // As the writer collects them.
        unspecified: vec![frame(
            ToleranceKind::SurfaceProfile,
            "U1",
            0.8,
            true,
            all.clone(),
        )],
        ..Pmi::default()
    };
    let second = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![top.clone()],
        }],
        tolerances: vec![frame(
            ToleranceKind::Flatness,
            "F2",
            0.1,
            false,
            vec![top.clone()],
        )],
        notes: vec![
            Note::new("SAME TEXT", NoteOn::Items(vec![bottom, side])),
            Note::new("SECOND PART", NoteOn::Part),
            Note::of_symbol(&weld, NoteOn::Items(vec![top])).unwrap(),
            Note::new("ON THE FLATNESS", NoteOn::Record(Record::Tolerance(0))),
        ],
        general: vec![General {
            cells: vec![Cell {
                class: "m".into(),
                of: Applies::Sizes {
                    from: 6.0,
                    to: 30.0,
                },
                limits: Some(Allowed::Length {
                    lower: -0.2,
                    upper: 0.2,
                }),
                text: String::new(),
            }],
            ..General::new("ISO 2768-1", "m")
        }],
        overall: vec![frame(
            ToleranceKind::SurfaceProfile,
            "G2",
            0.9,
            true,
            vec![],
        )],
        unspecified: vec![frame(
            ToleranceKind::SurfaceProfile,
            "U2",
            0.4,
            true,
            all.clone(),
        )],
        ..Pmi::default()
    };
    let turned = frame_of_turn();
    let child = |part, placement, name| Child {
        name,
        ..Child::new(part, placement)
    };
    let assembly = |bodies: [&Brep; 2], pmi: [Pmi<On>; 2]| {
        let [p, q] = pmi;
        let part = |name, body, pmi| Part {
            name,
            part_number: "",
            revision: "",
            bodies: vec![Body::new("Block", body)],
            children: vec![],
            pmi,
            ..Part::default()
        };
        let parts = [
            Part {
                name: "Root",
                part_number: "",
                revision: "",
                bodies: vec![],
                children: vec![
                    child(1, at([0.0, 0.0, 50.0]), "first"),
                    child(2, at([100.0, 0.0, 0.0]), "other"),
                    child(1, turned, "first, turned"),
                ],
                pmi: Pmi::default(),
                ..Part::default()
            },
            part("First", bodies[0], p),
            part("Second", bodies[1], q),
        ];
        run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap()
    };
    // The writer collects the faces without a tolerance itself.
    let collected = |mut pmi: Pmi<On>| {
        pmi.unspecified[0].items.clear();
        pmi
    };
    let given = [first, second];
    let w = assembly([&b, &b], given.clone().map(collected));
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    let got = read_pmi(&ex);
    assert_eq!(got.skipped, vec![]);
    // Two parts, not one for each of the three places.
    assert_eq!(got.parts.len(), 2);
    assert_eq!(imp.built.len(), 2);

    let tree = &imp.read.products;
    let mut again = Vec::new();
    for (k, (part, given)) in got.parts.iter().zip(&given).enumerate() {
        // Whose it is, by the file's own structure.
        let definition = rid(&get(&ex, part.shape).params()[2]);
        let at = tree
            .parts
            .iter()
            .position(|p| p.definition == definition)
            .unwrap();
        assert_eq!(tree.parts[at].name, ["First", "Second"][k]);
        let places: Vec<usize> = (0..tree.instances.len())
            .filter(|&i| tree.instances[i].part == at)
            .collect();
        assert_eq!(places.len(), [2, 1][k]);
        let entity = tree.bodies_of(places[0]).next().unwrap().body;
        for &i in &places {
            let bodies: Vec<u64> = tree.bodies_of(i).map(|p| p.body).collect();
            assert_eq!(bodies, [entity], "each place has the part's one body");
        }

        // On the file's entities: as given, on the faces of this part's body.
        let file = &w.faces[k + 1][0];
        let (want, left) = given.map(|o: &On| -> Result<Vec<FileItem>, ()> {
            let Item::Face(f) = o.item else { panic!() };
            let of = file.iter().filter(|x| x.0 == f);
            Ok(of.map(|x| FileItem::Face(x.1)).collect())
        });
        assert_eq!(left, vec![]);
        assert_eq!(part.pmi, want);

        // On the imported bodies: every item is on its own.
        let own = imp.built.iter().position(|b| b.entity == entity).unwrap();
        let back = on_bodies(&got, &imp.built).parts.remove(k);
        assert_eq!((back.shape, back.left), (part.shape, vec![]));
        let back = back.pmi;
        let mut seen = 0;
        let (to_file, _) = back.map(|o: &On| -> Result<Vec<FileItem>, ()> {
            assert_eq!(o.body, own);
            seen += 1;
            let Item::Face(f) = o.item else { panic!() };
            let of = imp.built[own].faces.iter().filter(|x| x.1 == f);
            Ok(of.map(|x| FileItem::Face(x.0)).collect())
        });
        // The datum, the flatness, the notes' and the 6 without a profile.
        assert_eq!(seen, [1 + 1 + 2 + 6, 1 + 1 + 3 + 6][k]);
        assert_eq!(to_file, want);
        let checked = check_unspecified(&back, &imp.built, &[own]);
        assert!(checked[0].is_right(), "{checked:?}");
        again.push((own, back));
    }
    let symbols = |k: usize| -> Vec<Symbol> {
        let notes = got.parts[k].pmi.notes.iter();
        notes.filter_map(|n| n.symbol()?.ok()).collect()
    };
    assert_eq!([symbols(0), symbols(1)], [[rough], [weld]]);

    // What came back, each part on its own body, writes the same records again.
    let [(p, first), (q, second)] = &again[..] else {
        panic!()
    };
    let alone = |pmi: &Pmi<On>| {
        pmi.map(|o| {
            Ok::<_, ()>(vec![On {
                body: 0,
                ..o.clone()
            }])
        })
        .0
    };
    let bodies = [&imp.built[*p].body, &imp.built[*q].body];
    let w2 = assembly(bodies, [alone(first), alone(second)]);
    let ex2 = parse(&w2.into_parts().0.text).unwrap().exchange;
    let got2 = read_pmi(&ex2);
    assert_eq!((got2.parts.len(), &got2.skipped), (2, &vec![]));
    for (a, b) in got2.parts.iter().zip(&got.parts) {
        let texts = |p: &Pmi<FileItem>| p.notes.iter().map(Note::text).collect::<Vec<_>>();
        assert_eq!(texts(&a.pmi), texts(&b.pmi));
        assert_eq!(a.pmi.general, b.pmi.general);
        assert_eq!(a.pmi.counts(), b.pmi.counts());
        assert_eq!(a.pmi.unspecified[0].items.len(), 6);
    }
    assert_eq!(named(&ex2, "DEFAULT_TOLERANCE_TABLE").len(), 1);
}

/// A quarter turn about z and a move.
fn frame_of_turn() -> Frame {
    frame([0.0, 200.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0])
}
