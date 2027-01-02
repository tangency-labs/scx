// Written for solidcorex (scx#561). Apache-2.0.
//! The unused records of a file written back with its parts: read, saved, written with what the
//! anchors are now, read again. The truths are the records each test puts into the file of a box and the
//! places of the box's faces.

use std::collections::BTreeSet;

use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::nets::{self, Anchor, FileId, Limits, Net, Nets, PartRecord, PmiEntity};
use scx_step::pmi::{Loss, Partial};
use scx_step::write::{
    Element, FileNames, KeptNets, NetCause, NetPlace, NewItem, Omitted, plan, plan_files,
    write_files,
};

#[path = "filters.rs"]
mod filters;

const SIZE: V = [40.0, 24.0, 10.0];

/// A file that was read: its bodies and what a caller keeps beside them.
struct Was {
    ex: Exchange,
    imp: Import,
    nets: Arc<Nets>,
}

impl Was {
    fn new(ex: Exchange) -> Self {
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
        let nets = nets::read(&ex, &ReadOptions::default(), &Limits::default()).unwrap();
        assert!(nets.left_out().is_empty());
        // What is written comes from a text, as in a caller that saved its design in between.
        let saved = Nets::from_text(&nets.to_text().unwrap(), Nets::text_limits()).unwrap();
        assert_eq!(saved, nets);
        assert!(nets.is_empty() || saved.file() == FileId::of(&ex));
        let nets = Arc::new(saved);
        Self { ex, imp, nets }
    }

    /// The bodies of the file and their PMI as part 0 of another write.
    fn part(&self) -> Part<'_> {
        let bodies = self.imp.built.iter();
        let read = read_pmi(&self.ex);
        let pmi = on_bodies(&read, &self.imp.built).parts;
        assert!(pmi.len() < 2 && pmi.iter().all(|p| p.left.is_empty()));
        Part {
            name: "Box",
            bodies: bodies.map(|b| Body::new("Box", &b.body)).collect(),
            pmi: pmi.into_iter().next().map(|p| p.pmi).unwrap_or_default(),
            ..Part::default()
        }
    }

    /// What an anchor is in [`Was::part`].
    fn now(&self, anchor: Anchor) -> Option<NewItem> {
        let built = || self.imp.built.iter().enumerate();
        match anchor {
            Anchor::Part { .. } => Some(NewItem::Part(0)),
            Anchor::Body(entity) => {
                let body = built().find(|(_, b)| b.entity == entity)?.0;
                Some(NewItem::Body { part: 0, body })
            }
            Anchor::Face(id) => built().find_map(|(k, b)| {
                Some(NewItem::Face {
                    part: 0,
                    body: k,
                    face: b.faces.iter().find(|f| f.0 == id)?.1,
                })
            }),
            Anchor::Edge(id) => built().find_map(|(k, b)| {
                Some(NewItem::Edge {
                    part: 0,
                    body: k,
                    edge: b.edges.iter().find(|e| e.0 == id)?.1,
                })
            }),
            Anchor::Vertex(id) => built().find_map(|(k, b)| {
                Some(NewItem::Vertex {
                    part: 0,
                    body: k,
                    vertex: b.vertices.iter().find(|v| v.0 == id)?.1,
                })
            }),
            Anchor::Pmi { record, .. } => Some(NewItem::Record { part: 0, record }),
            _ => None,
        }
    }

    fn net(&self, k: usize) -> &Net {
        self.nets.iter().nth(k).unwrap()
    }

    fn kept(&self) -> KeptNets {
        KeptNets::new(Arc::clone(&self.nets), |anchor| self.now(anchor))
    }

    /// Writes the bodies with all nets and reads the file.
    fn again(&self) -> (Written, Self) {
        self.with(&keeping(self.kept()))
    }

    fn with(&self, opts: &WriteOptions) -> (Written, Self) {
        let w = run(|cx| write(&[self.part()], 0, opts, cx)).unwrap();
        let read = Self::new(parse(&w.clone().into_parts().0.text).unwrap().exchange);
        (w, read)
    }

    /// Which anchor an item is, told by where it is: the ends of an edge, the corners of a face.
    fn told(&self, id: u64) -> String {
        let anchor = self.nets.anchor(id).unwrap();
        let corners = |item: Item, b: &Brep| {
            let ends = |e: EdgeId| b.edge(e).unwrap().ends().to_vec();
            let mut all: Vec<VertexId> = match item {
                Item::Edge(e) => ends(e),
                Item::Vertex(v) => vec![v],
                Item::Centre(_)
                | Item::CentreOf(_)
                | Item::Construction(_)
                | Item::Curves(_)
                | Item::Curve { .. } => panic!(),
                Item::Face(f) => {
                    let face = b.face(f).unwrap();
                    let uses = face.loops().flat_map(scx_brep::Loop::uses);
                    uses.flat_map(|u| ends(u.edge().id())).collect()
                }
            };
            all.sort();
            all.dedup();
            let mut all: Vec<_> = all
                .into_iter()
                .map(|v| point(b, v).map(|x| x.round()))
                .collect();
            all.sort_by(|a, b| a.partial_cmp(b).unwrap());
            format!("{all:?}")
        };
        match (anchor, self.now(anchor)) {
            (_, Some(NewItem::Face { body, face, .. })) => {
                corners(Item::Face(face), &self.imp.built[body].body)
            }
            (_, Some(NewItem::Edge { body, edge, .. })) => {
                corners(Item::Edge(edge), &self.imp.built[body].body)
            }
            (_, Some(NewItem::Vertex { body, vertex, .. })) => {
                corners(Item::Vertex(vertex), &self.imp.built[body].body)
            }
            (Anchor::Part { record, .. }, now) => format!("{record:?} {now:?}"),
            (Anchor::Pmi { record, entity, .. }, now) => format!("{record:?} {entity:?} {now:?}"),
            (_, now) => format!("{now:?}"),
        }
    }

    /// A net without its entity ids: each record with the place in the net or the anchor for each
    /// reference, and the anchors that name it.
    fn form(&self, net: &Net) -> Vec<String> {
        let label = |id: u64| match net.records().binary_search(&id) {
            Ok(k) => format!("<record {k}>"),
            Err(_) => format!("<{}>", self.told(id)),
        };
        let root = label(net.root());
        let mut out = vec![
            format!("{:?}", net.what().collect::<Vec<_>>()),
            format!("{:?} {root}", net.edition()),
        ];
        for id in net.records() {
            let mut text = String::new();
            for r in self.nets.low_level().get(*id).unwrap().records() {
                text += &format!("{}{:?}", r.name, r.params);
            }
            let mut pieces = text.split("Ref(");
            let mut said = pieces.next().unwrap().to_owned();
            for piece in pieces {
                let (id, rest) = piece.split_once(')').unwrap();
                said += &(label(id.parse().unwrap()) + rest);
            }
            for by in self.nets.named_by(*id) {
                said += &format!(" in {}", self.told(*by));
            }
            out.push(said);
        }
        out
    }

    fn forms(&self) -> Vec<Vec<String>> {
        self.nets.iter().map(|n| self.form(n)).collect()
    }
}

fn keeping(kept: KeptNets) -> WriteOptions {
    WriteOptions::default().without_validation().keeping(kept)
}

/// The ids of the records of `ex` of one kind.
fn all_of(ex: &Exchange, kind: &str) -> Vec<u64> {
    let all = ex.instances().filter(|(_, e)| e.has(kind));
    all.map(|(id, _)| id).collect()
}

/// `text` with `records` in it. In these, `@KIND` is the file's first record of that kind and
/// `@KIND.2` the third.
fn beside(text: &str, records: &str) -> Exchange {
    let ex = parse(text).unwrap().exchange;
    let mut said = String::new();
    let mut pieces = records.split('@');
    said += pieces.next().unwrap();
    for piece in pieces {
        let end = piece.find(|c: char| !(c.is_ascii_uppercase() || "_.0123456789".contains(c)));
        let (kind, rest) = piece.split_at(end.unwrap());
        let (kind, k) = kind.split_once('.').unwrap_or((kind, "0"));
        let id = all_of(&ex, kind)[k.parse::<usize>().unwrap()];
        said += &format!("#{id}{rest}");
    }
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let text = format!("{data}{said}\nENDSEC;{end}");
    parse(&text).unwrap().exchange
}

/// The file of a box as the crate writes it.
fn box_file() -> String {
    let w = written(&block([0.0; 3], SIZE), "Box");
    w.into_parts().0.text
}

/// A file of a box with `records` beside it.
fn boxed(records: &str) -> Was {
    Was::new(beside(&box_file(), records))
}

/// A requirement `#n1` on a face, by the records `#n0` to `#n3`.
fn requirement(n: u64, face: &str) -> String {
    format!(
        "#{n}0=REQUIREMENT_ASSIGNMENT('R{n}','flat within 0.1','','');
#{n}1=REQUIREMENT_ASSIGNED_OBJECT(#{n}0,(#{n}2));
#{n}2=SHAPE_ASPECT('seat',$,@PRODUCT_DEFINITION_SHAPE,.T.);
#{n}3=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{n}2,@ADVANCED_BREP_SHAPE_REPRESENTATION,{face});
"
    )
}

fn left(w: &Written) -> Vec<(NetPlace, NetCause)> {
    left_of(&w.omitted)
}

/// The text `text` of saved nets with the check value of what it says now.
fn sealed(text: &str) -> String {
    use std::hash::Hasher;
    let body = text.split_once('\n').unwrap().1;
    let mut to = scx_base::hash::FixedHasher::default();
    body.lines().for_each(|line| to.write(line.as_bytes()));
    format!("SCX-STEP-NETS 1 {:016X}\n{body}", to.finish())
}

fn left_of(omitted: &[(usize, Omitted)]) -> Vec<(NetPlace, NetCause)> {
    let nets = omitted.iter().filter_map(|(_, o)| match o {
        Omitted::Net { at, cause } => Some((*at, *cause)),
        _ => None,
    });
    nets.collect()
}

const fn net(net: usize) -> NetPlace {
    NetPlace { kept: 0, net }
}

/// The table of scx#561: a net written with the same box and read again is the same net, on the
/// same face, with equal attribute values.
#[test]
fn a_net_reads_back_as_it_was() {
    let was = boxed(&requirement(90001, "@ADVANCED_FACE.2"));
    let (w, now) = was.again();
    assert_eq!(w.omitted, vec![]);
    assert_eq!((w.nets.nets.len(), w.nets.records), (1, 4));
    assert_eq!(w.nets.nets[0].at, net(0));
    assert_eq!(w.nets.nets[0].root, now.net(0).root());
    assert_eq!(w.edition, Ap242Edition::First);
    assert_eq!(was.forms(), now.forms());
    let form = now.forms().concat().join("\n");
    assert!(
        form.contains("flat within 0.1") && form.contains("seat"),
        "{form}"
    );
    // The usage names the representation that has the face.
    let usage = all_of(&now.ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE")[0];
    let rep = all_of(&now.ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let usage = &now.ex.get(usage).unwrap().records()[0].params;
    assert_eq!(usage[3], Param::Ref(rep));
    let said = w.nets.to_string();
    assert!(said.contains("neither interpreted nor checked"), "{said}");
    // All before it is the file without the net.
    let plain = run(|cx| {
        write(
            &[was.part()],
            0,
            &WriteOptions::default().without_validation(),
            cx,
        )
    });
    let plain = plain.unwrap().into_parts().0.exchange;
    let same = plain.instances().zip(now.ex.instances());
    assert_eq!(same.filter(|(a, b)| a == b).count(), plain.len());
    assert_eq!(now.ex.len(), plain.len() + 4);
}

// An AP242 record the import does not use. The number in the string is not a link to the seat.
const INDEPENDENT: &str = "#900001=REQUIREMENT_ASSIGNMENT('independent','#900012','','');";

/// scx#935, scx#561: after an edit the caller supplies the successors of the old face.
/// Only the requirement on that face needs a unique successor.
#[test]
fn unused_nets_follow_the_callers_face_mapping_after_an_edit() {
    let was = boxed(&format!(
        "{INDEPENDENT}{}",
        requirement(90001, "@ADVANCED_FACE")
    ));
    assert_eq!(was.net(0).records(), [900_001]);
    assert!(was.net(0).anchors().is_empty());
    assert_eq!(was.net(1).records(), [900_010, 900_011, 900_012, 900_013]);
    let old = all_of(&was.ex, "ADVANCED_FACE")[0];

    // Make the box taller and put the seat on a different face by hand for comparison.
    // Only the original file's saved nets go to the writer.
    let mut size = SIZE;
    size[2] += 5.0;
    let text = written(&block([0.0; 3], size), "Box").into_parts().0.text;
    let edited = Was::new(beside(&text, &requirement(90001, "@ADVANCED_FACE.4")));
    let faces = all_of(&edited.ex, "ADVANCED_FACE");
    assert_ne!(was.told(old), edited.told(faces[4]));
    let successors = [4, 5].map(|i| edited.now(Anchor::Face(faces[i])).unwrap());
    let with = |items: &[NewItem]| {
        keeping(KeptNets::new(Arc::clone(&was.nets), |anchor| {
            if anchor == Anchor::Face(old) {
                items.to_vec()
            } else {
                was.now(anchor).into_iter().collect()
            }
        }))
    };

    // Compare the references by the corners of the face they reach, not by entity numbers.
    let (w, now) = edited.with(&with(&successors[..1]).refusing_unwritable());
    assert!(w.omitted.is_empty());
    assert_eq!((w.nets.nets.len(), w.nets.records), (2, 5));
    assert_eq!(
        now.forms(),
        [was.form(was.net(0)), edited.form(edited.net(0))]
    );
    whole(&now.ex);

    for (items, cause) in [
        (&successors[..0], NetCause::NoItem { anchor: old }),
        (
            &successors[..],
            NetCause::Split {
                anchor: old,
                items: 2,
            },
        ),
    ] {
        let opts = with(items);
        let planned = run(|cx| plan(&[edited.part()], 0, &opts, cx)).unwrap();
        let (w, now) = edited.with(&opts);
        assert_eq!(planned.omitted, w.omitted);
        assert_eq!(left(&w), [(net(1), cause)]);
        assert_eq!((w.nets.nets.len(), w.nets.records), (1, 1));
        assert_eq!(w.nets.nets[0].at, net(0));
        assert_eq!(now.forms(), [was.form(was.net(0))]);
        assert_eq!(all_of(&now.ex, "REQUIREMENT_ASSIGNMENT").len(), 1);
        for kind in [
            "REQUIREMENT_ASSIGNED_OBJECT",
            "SHAPE_ASPECT",
            "GEOMETRIC_ITEM_SPECIFIC_USAGE",
        ] {
            assert!(all_of(&now.ex, kind).is_empty(), "{kind}");
        }
        whole(&now.ex);
        let strict = opts.refusing_unwritable();
        let err = run(|cx| write(&[edited.part()], 0, &strict, cx)).unwrap_err();
        assert!(matches!(err, WriteError::Net { at, cause: c } if at == net(1) && c == cause));
    }
}

/// With no nets handed back, even a strict write has nothing to omit. The import gave the warning.
#[test]
fn unused_nets_not_handed_to_the_writer_are_reported_on_import() {
    let was = boxed(INDEPENDENT);
    assert!(was.imp.read.report.warnings.iter().any(|w| matches!(
        w,
        ImportWarning::Unused { what, count: 1, first: 900_001 } if what == "requirements and evidence"
    )));
    let opts = WriteOptions::default()
        .without_validation()
        .refusing_unwritable();
    let (w, now) = was.with(&opts);
    assert!(w.omitted.is_empty());
    assert_eq!((w.nets.nets.len(), w.nets.records), (0, 0));
    assert!(now.nets.is_empty());
    assert!(all_of(&now.ex, "REQUIREMENT_ASSIGNMENT").is_empty());
}

/// The table of scx#561: a person that two requirements share is written once.
#[test]
fn what_two_nets_share_is_written_once() {
    let was = boxed(&format!(
        "{}{}#900031=PERSON('p','Doe','Jo',$,$,$);
#900032=ORGANIZATION('o','Works','');
#900033=PERSON_AND_ORGANIZATION(#900031,#900032);
#900034=PERSON_AND_ORGANIZATION_ROLE('creator');
#900035=APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT(#900033,#900034,(#900010));
#900036=APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT(#900033,#900034,(#900020));",
        requirement(90001, "@ADVANCED_FACE"),
        requirement(90002, "@ADVANCED_FACE.1"),
    ));
    let (w, now) = was.again();
    assert_eq!(w.omitted, vec![]);
    assert_eq!((w.nets.nets.len(), w.nets.records), (2, 14));
    assert_eq!(all_of(&now.ex, "PERSON").len(), 1);
    assert_eq!(was.forms(), now.forms());
    // And once more.
    assert_eq!(now.again().1.forms(), was.forms());
}

/// The table of scx#561: a net with an anchor that is gone is left out as a whole and listed, and
/// the other is written.
#[test]
fn a_net_without_its_anchor_is_left_out() {
    let was = boxed(&format!(
        "{}{}",
        requirement(90001, "@ADVANCED_FACE"),
        requirement(90002, "@ADVANCED_FACE.1"),
    ));
    let gone = all_of(&was.ex, "ADVANCED_FACE")[0];
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| {
        let there = anchor != Anchor::Face(gone);
        was.now(anchor).filter(|_| there)
    });
    let (w, now) = was.with(&keeping(kept.clone()));
    let cause = NetCause::NoItem { anchor: gone };
    assert_eq!(left(&w), [(net(0), cause)]);
    assert_eq!((w.nets.nets.len(), w.nets.records), (1, 4));
    assert_eq!(w.nets.nets[0].at, net(1));
    assert_eq!(now.forms(), was.forms()[1..]);
    assert_eq!(all_of(&now.ex, "REQUIREMENT_ASSIGNMENT").len(), 1);
    // The plan says the same, and a caller that wants all or nothing has the cause.
    let opts = keeping(kept);
    let planned = run(|cx| plan(&[was.part()], 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);
    let refused = run(|cx| write(&[was.part()], 0, &opts.refusing_unwritable(), cx));
    let refused = refused.unwrap_err();
    assert!(matches!(refused, WriteError::Net { at, cause: c } if at == net(0) && c == cause));
    assert_eq!(
        refused.to_string(),
        "net 0 of the kept nets 0 does not write"
    );
    let why = std::error::Error::source(&refused).unwrap().to_string();
    assert!(why.contains(&format!("#{gone}")), "{why}");
}

/// The table of scx#561: a net of an edition 4 record is left out of a file in edition 1. With no
/// edition named the file is in the fourth and has it.
#[test]
fn a_net_the_edition_does_not_have_is_left_out() {
    let was = boxed(&format!(
        "{}#900020=REQUIREMENT_ASSIGNMENT('R','','',#900021);
#900021=V4_UUID_ATTRIBUTE('0b3f6a8e-37f0-4f0e-9a39-5d5a4b1f9d10',(@PRODUCT_DEFINITION));",
        requirement(90001, "@ADVANCED_FACE"),
    ));
    let lowest = keeping(was.kept());
    let (w, now) = was.with(&lowest);
    assert_eq!(w.edition, Ap242Edition::Fourth);
    assert!(
        w.needing
            .iter()
            .any(|n| matches!(n.element, Element::Net { at } if at == net(1)))
    );
    assert!(
        !w.needing
            .iter()
            .any(|n| matches!(n.element, Element::Net { at } if at == net(0)))
    );
    assert_eq!(was.forms(), now.forms());
    let first = lowest.in_edition(Ap242Edition::First);
    let (w, now) = was.with(&first);
    assert_eq!(w.edition, Ap242Edition::First);
    let (first, last) = (Ap242Edition::Fourth, Ap242Edition::Fourth);
    let cause = NetCause::Edition { first, last };
    assert_eq!(left(&w), [(net(1), cause)]);
    assert_eq!(cause.to_string(), "it needs edition 4 of AP242");
    assert_eq!(now.forms(), was.forms()[..1]);
}

/// A record that only the lists of another net have is none of a net, so an edition cannot get one
/// that way: such a text is refused, whichever of its nets a write would ask for. With the record
/// in the lists of both, each net needs its edition.
#[test]
fn a_net_has_what_its_records_name() {
    let file = |first: &str| {
        boxed(&format!(
            "#900010=REQUIREMENT_ASSIGNMENT('A','','',{first});
#900020=REQUIREMENT_ASSIGNMENT('B','','',#900021);
#900021=V4_UUID_ATTRIBUTE('0b3f6a8e-37f0-4f0e-9a39-5d5a4b1f9d10',(@PRODUCT_DEFINITION));"
        ))
    };
    let apart = file("''");
    let text = apart.nets.to_text().unwrap();
    let a = "#900010=REQUIREMENT_ASSIGNMENT('A','','','')";
    assert!(text.contains(a), "{text}");
    let named = text.replacen(a, "#900010=REQUIREMENT_ASSIGNMENT('A','','',#900021)", 1);
    let load = |text: &str| Nets::from_text(&sealed(text), Nets::text_limits());
    let outside = nets::LoadError::Outside {
        root: 900_010,
        id: 900_021,
    };
    assert_eq!(load(&named).unwrap_err(), outside);
    // In its records it brings its own anchor, which the net has to have too.
    let at = named.find("NET(#900010,").unwrap();
    let net_a = &named[at..at + named[at..].find(";\n").unwrap()];
    let more = net_a.replacen("(#900010)", "(#900010,#900021)", 1);
    assert_ne!(more, net_a);
    let definition = all_of(&apart.ex, "PRODUCT_DEFINITION")[0];
    let outside = nets::LoadError::Outside {
        root: 900_010,
        id: definition,
    };
    assert_eq!(load(&named.replacen(net_a, &more, 1)).unwrap_err(), outside);
    let whole = more.replacen(",(),())", &format!(",(#{definition}),())"), 1);
    assert_ne!(whole, more);
    let saved = load(&named.replacen(net_a, &whole, 1)).unwrap();

    // The same as from a file in which both name it.
    let was = file("#900021");
    let lists = |nets: &Nets| -> Vec<(Vec<u64>, Vec<u64>, Option<Ap242Edition>)> {
        let of = |n: &Net| (n.records().to_vec(), n.anchors().to_vec(), n.edition());
        nets.iter().map(of).collect()
    };
    assert_eq!(lists(&saved), lists(&was.nets));
    let (first, last) = (Ap242Edition::Fourth, Ap242Edition::Fourth);
    let cause = NetCause::Edition { first, last };
    let in_first = |kept| keeping(kept).in_edition(Ap242Edition::First);
    let (w, now) = was.with(&in_first(was.kept()));
    assert_eq!(left(&w), [(net(0), cause), (net(1), cause)]);
    assert_eq!(now.nets.len(), 0);
    let (w, _) = was.with(&in_first(was.kept().only(|n| n.root() == 900_010)));
    assert_eq!(left(&w), [(net(0), cause)]);
    let (w, now) = was.again();
    assert_eq!(
        (left(&w), w.nets.nets.len(), w.nets.records),
        (vec![], 2, 3)
    );
    assert_eq!(all_of(&now.ex, "V4_UUID_ATTRIBUTE").len(), 1);
    assert_eq!(now.forms(), was.forms());
}

/// The representations of two parts whose contexts share a unit, one of them with a unit that no
/// file can have beside it: only the list of that one is not written again, whichever is looked at
/// first and wherever the bad unit is.
#[test]
fn a_context_that_cannot_be_written_takes_no_other_with_it() {
    let (_, tree) = tree();
    let mut text = scx_p21::write(&tree.ex).unwrap();
    // Each representation has a plane too, and a context of its own.
    let reps = all_of(&tree.ex, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    for (k, rep) in reps.iter().enumerate() {
        let items = tree.ex.get(*rep).unwrap().records()[0].params[1].clone();
        let items = items.as_list().unwrap().iter().filter_map(Param::as_ref_id);
        let items: String = items.map(|id| format!(",#{id}")).collect();
        let from = text
            .find(&format!(
                "
#{rep}="
            ))
            .unwrap();
        let end = from
            + text[from..]
                .find(
                    ";
",
                )
                .unwrap();
        let own = format!(
            "
#{rep}=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#91000{}{items}),#90013{k})",
            k + 1
        );
        text.replace_range(from..end, &own);
    }
    let (bad, good) = ("#900120", "#900123");
    for (bad_at, units) in [
        (0, [bad, good]),
        (0, [good, bad]),
        (1, [bad, good]),
        (1, [good, bad]),
    ] {
        let context = |k: usize| {
            let own = if k == bad_at {
                units.join(",")
            } else {
                good.to_owned()
            };
            format!(
                "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((@LENGTH_UNIT,\
@PLANE_ANGLE_UNIT,@SOLID_ANGLE_UNIT,{own}))REPRESENTATION_CONTEXT('',''))"
            )
        };
        let records = format!(
            "#910001=PLANE('one',#910003);
#910002=PLANE('two',#910003);
#910003=AXIS2_PLACEMENT_3D('',#910004,$,$);
#910004=CARTESIAN_POINT('',(1.,2.,3.));
#900120=(CONVERSION_BASED_UNIT('odd',#900121)MASS_UNIT()NAMED_UNIT(#900122));
#900121=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(1.E999),#900123);
#900122=DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.);
#900123=(MASS_UNIT()NAMED_UNIT(*)SI_UNIT(.KILO.,.GRAM.));
#900130={};
#900131={};",
            context(0),
            context(1),
        );
        let was = Was::new(beside(&text, &records));
        let planes: Vec<u64> = was.nets.iter().map(Net::root).collect();
        assert!(planes.ends_with(&[910_001, 910_002]), "{planes:?}");
        let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| tree_now(&was, anchor));
        let kept = kept.only(|net| [910_001, 910_002].contains(&net.root()));
        let built: Vec<Brep> = was.imp.built.iter().map(|b| b.body.clone()).collect();
        let built: [Brep; 2] = built.try_into().unwrap();
        let w = run(|cx| write(&tree_parts(&built), 0, &keeping(kept), cx)).unwrap();
        let unnamed: Vec<_> = w.omitted.iter().map(|(_, o)| o).collect();
        let [Omitted::Unnamed(unnamed)] = unnamed[..] else {
            panic!("{bad_at} {units:?}: {unnamed:?}")
        };
        let lost = (planes[planes.len() - 2 + bad_at], reps[bad_at]);
        assert_eq!((unnamed.record, unnamed.by), lost);
        // The list of the other is there, in a context with the unit of that.
        let ex = w.into_parts().0.exchange;
        let listed = |name: &str| {
            let named =
                |id: &u64| ex.get(*id).unwrap().records()[0].params[0] == Param::Str(name.into());
            let planes: Vec<u64> = all_of(&ex, "PLANE").into_iter().filter(named).collect();
            let [plane] = planes[..] else {
                panic!("{name}: {planes:?}")
            };
            let list = Param::List(vec![Param::Ref(plane)]);
            let reps = all_of(&ex, "SHAPE_REPRESENTATION").into_iter();
            reps.filter(|id| ex.get(*id).unwrap().records()[0].params[1] == list)
                .count()
        };
        let mut lists = [1, 1];
        lists[bad_at] = 0;
        assert_eq!(["one", "two"].map(listed), lists);
        assert_eq!(all_of(&ex, "MASS_UNIT").len(), 1);
    }
}

/// An entity type that a later edition dropped: the nets that need two editions are not in one
/// file, and one with both types is in none.
#[test]
fn a_net_of_a_dropped_entity_type_is_left_out_of_a_later_edition() {
    let was = boxed(
        "#900010=REQUIREMENT_ASSIGNMENT('A','','',#900011);
#900011=SEAM_EDGE('',*,*,@EDGE_CURVE,.T.,$);
#900020=REQUIREMENT_ASSIGNMENT('B','','',#900021);
#900021=V4_UUID_ATTRIBUTE('0b3f6a8e-37f0-4f0e-9a39-5d5a4b1f9d10',(@PRODUCT_DEFINITION));
#900030=REQUIREMENT_ASSIGNMENT(#900011,'','',#900021);
#900040=REQUIREMENT_ASSIGNMENT('','','',#900041);
#900041=!OURS('');",
    );
    let (w, _) = was.again();
    assert_eq!(w.edition, Ap242Edition::Fourth);
    let (first, last) = (Ap242Edition::Second, Ap242Edition::Third);
    let causes = [
        (net(0), NetCause::Edition { first, last }),
        (net(2), NetCause::NoEdition),
        (net(3), NetCause::NoEdition),
    ];
    assert_eq!(left(&w), causes);
    let said = causes[0].1.to_string();
    assert_eq!(
        said,
        "only editions 2 to 3 of AP242 have all its entity types"
    );
    // Without the one that needs the fourth, the file is in the second.
    let opts = keeping(was.kept().only(|net| net.root() != 900_020));
    let (w, now) = was.with(&opts);
    assert_eq!(w.edition, Ap242Edition::Second);
    assert_eq!(left(&w), causes[1..]);
    assert_eq!(now.forms(), was.forms()[..1]);
}

/// A real too large for one is read as infinite, which no file can state: its net is left out.
#[test]
fn a_net_with_a_value_that_cannot_be_written_is_left_out() {
    let was = boxed(
        "#900010=REQUIREMENT_ASSIGNMENT('A','','',#900011);
#900011=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(1.E999),$);
#900020=REQUIREMENT_ASSIGNMENT('B','','',@PRODUCT_DEFINITION);",
    );
    let (w, now) = was.again();
    let cause = NetCause::NoForm { record: 900_011 };
    assert_eq!(left(&w), [(net(0), cause)]);
    assert_eq!(
        cause.to_string(),
        "its record #900011 has a value with no part-21 form"
    );
    assert_eq!(now.forms(), was.forms()[1..]);
}

/// An approval of 200,000 things and a usage of as many items: a record is gone through a few
/// times, not once for each reference in it, which would not end here.
#[test]
fn a_long_record_is_written_in_a_few_walks() {
    let many = |what: &str| vec![what; 200_000].join(",");
    let was = boxed(&format!(
        "#900010=APPLIED_APPROVAL_ASSIGNMENT(#900011,({}));
#900011=APPROVAL(#900012,'');
#900012=APPROVAL_STATUS('approved');
#900013=APPLIED_APPROVAL_ASSIGNMENT(#900011,(#900014));
#900014=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',@PRODUCT_DEFINITION_SHAPE,
@ADVANCED_BREP_SHAPE_REPRESENTATION,SET_REPRESENTATION_ITEM(({})));",
        many("@PRODUCT_DEFINITION"),
        many("#900012")
    ));
    let (w, now) = was.again();
    assert_eq!((left(&w), w.nets.records), (vec![], 5));
    assert_eq!(now.nets.records(), 5);
}

/// Records that refer to themselves and in a ring of 1000.
#[test]
fn a_ring_is_written_as_a_ring() {
    let ring: String = (0..1000)
        .map(|i| {
            format!(
                "#{}=REQUIREMENT_ASSIGNMENT(#{},'','','');\n",
                900_000 + i,
                900_000 + (i + 1) % 1000
            )
        })
        .collect();
    let was = boxed(&format!(
        "{ring}#899999=REQUIREMENT_ASSIGNMENT(#899999,'','','');"
    ));
    let (w, now) = was.again();
    assert_eq!((left(&w), w.nets.records), (vec![], 1001));
    assert_eq!(was.forms(), now.forms());
}

/// An anchor that becomes another kind of thing, or one the file does not have, says so.
#[test]
fn an_anchor_has_to_be_what_it_was() {
    let was = boxed(&requirement(90001, "@ADVANCED_FACE"));
    let face = all_of(&was.ex, "ADVANCED_FACE")[0];
    let shape = all_of(&was.ex, "PRODUCT_DEFINITION_SHAPE")[0];
    let edge = was.imp.built[0].edges[0].1;
    let none = FaceId::from_raw(7777);
    let causes = |item: NewItem| {
        let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| match anchor {
            Anchor::Face(_) => Some(item),
            anchor => was.now(anchor),
        });
        let (w, now) = was.with(&keeping(kept));
        assert_eq!((now.nets.len(), w.nets.records), (0, 0));
        left(&w)
    };
    let new = |part, body, face| NewItem::Face { part, body, face };
    for item in [
        NewItem::Edge {
            part: 0,
            body: 0,
            edge,
        },
        NewItem::Part(0),
        NewItem::Mesh(0),
    ] {
        assert_eq!(
            causes(item),
            [(net(0), NetCause::OtherKind { anchor: face, item })]
        );
    }
    let own = was.imp.built[0].faces[0].1;
    for item in [new(0, 0, none), new(0, 1, own), new(1, 0, own)] {
        assert_eq!(
            causes(item),
            [(net(0), NetCause::NotWritten { anchor: face, item })]
        );
    }
    let item = NewItem::Part(3);
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| match anchor {
        Anchor::Part { .. } => Some(item),
        anchor => was.now(anchor),
    });
    let (w, _) = was.with(&keeping(kept));
    let [(_, NetCause::NotWritten { anchor, item: i })] = left(&w)[..] else {
        panic!("{:?}", w.omitted)
    };
    assert_eq!((anchor, i), (shape, item));
}

/// The records of the part, its body, an edge and a corner are led to the new ones.
#[test]
fn every_record_of_the_part_is_led_to_its_own() {
    let was = boxed(
        "#900001=REQUIREMENT_ASSIGNMENT('R','','','');
#900002=REQUIREMENT_ASSIGNED_OBJECT(#900001,(@PRODUCT,@PRODUCT_DEFINITION_FORMATION,\
@PRODUCT_DEFINITION,@PRODUCT_DEFINITION_SHAPE,@ADVANCED_BREP_SHAPE_REPRESENTATION,\
@MANIFOLD_SOLID_BREP,@EDGE_CURVE.5,@VERTEX_POINT.3,@ADVANCED_FACE.4));",
    );
    let (w, now) = was.again();
    assert_eq!(left(&w), []);
    assert_eq!(was.forms(), now.forms());
    let form = now.forms().concat().join("\n");
    for record in [
        PartRecord::Product,
        PartRecord::Version,
        PartRecord::Definition,
        PartRecord::Shape,
        PartRecord::Representation,
    ] {
        assert!(form.contains(&format!("<{record:?} ")), "{form}");
    }
}

/// A free surface in the representation of the part, on a layer, hidden and styled: each list is
/// written again with what is in it.
#[test]
fn the_lists_that_name_a_net_are_written_again() {
    let text = box_file();
    let ex = parse(&text).unwrap().exchange;
    let body = all_of(&ex, "MANIFOLD_SOLID_BREP")[0];
    let text = text.replacen(&format!("(#{body},"), &format!("(#900001,#{body},"), 1);
    let was = Was::new(beside(
        &text,
        "#900001=PLANE('axis',#900002);
#900002=AXIS2_PLACEMENT_3D('',#900003,$,$);
#900003=CARTESIAN_POINT('',(0.,0.,0.));
#900004=STYLED_ITEM('',(),#900001);
#900005=PRESENTATION_LAYER_ASSIGNMENT('L','of centre lines',(#900001,@ADVANCED_FACE));
#900006=INVISIBILITY((#900004));",
    ));
    assert_eq!(was.nets.len(), 1);
    let (w, now) = was.again();
    assert_eq!(w.omitted, vec![]);
    assert_eq!(w.nets.records, 4);
    let lists = |ex: &Exchange, kind: &str| -> Vec<Vec<Param>> {
        let all = all_of(ex, kind).into_iter();
        all.map(|id| ex.get(id).unwrap().records()[0].params.clone())
            .collect()
    };
    let one = |kind: &str| Param::List(vec![Param::Ref(*all_of(&now.ex, kind).last().unwrap())]);
    let layer = [
        Param::Str("L".into()),
        Param::Str("of centre lines".into()),
        one("PLANE"),
    ];
    assert_eq!(
        lists(&now.ex, "PRESENTATION_LAYER_ASSIGNMENT"),
        [layer.to_vec()]
    );
    let hidden = lists(&now.ex, "INVISIBILITY");
    assert_eq!(hidden, [vec![one("STYLED_ITEM")]]);
    // The curve is in a representation of its own beside the part's, in the units it was in.
    let reps = lists(&now.ex, "SHAPE_REPRESENTATION");
    assert_eq!(reps.iter().filter(|r| r[1] == one("PLANE")).count(), 1);
    // A reader has it as a curve of the part, which it does not use.
    let what = |was: &Was| {
        was.nets
            .iter()
            .flat_map(|n| n.what().map(str::to_owned))
            .collect::<Vec<_>>()
    };
    assert_eq!(what(&was), what(&now));

    // The lists of a part that is gone have nothing to be in: the curve was of that part.
    let rep = all_of(&was.ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let kept = KeptNets::new(Arc::clone(&was.nets), |_| None);
    let (w, now) = was.with(&keeping(kept));
    assert_eq!(left(&w), [(net(0), NetCause::NoItem { anchor: rep })]);
    assert!(all_of(&now.ex, "INVISIBILITY").is_empty());
}

/// The usage of an axis that only the representation of the part has names the one the axis is in
/// now, a map the one with the body.
#[test]
fn the_usage_of_a_listed_axis_names_its_representation() {
    let text = box_file();
    let ex = parse(&text).unwrap().exchange;
    let body = all_of(&ex, "MANIFOLD_SOLID_BREP")[0];
    let text = text.replacen(&format!("(#{body},"), &format!("(#900001,#{body},"), 1);
    let records = "#900001=AXIS2_PLACEMENT_3D('axis',#900002,$,$);
#900002=CARTESIAN_POINT('',(1.,2.,3.));
#900010=REQUIREMENT_ASSIGNED_OBJECT(#900011,(#900012));
#900011=REQUIREMENT_ASSIGNMENT('A','','',#900013);
#900012=SHAPE_ASPECT('','',@PRODUCT_DEFINITION_SHAPE,.T.);
#900013=REPRESENTATION_MAP(#900001,@ADVANCED_BREP_SHAPE_REPRESENTATION);
#900014=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#900012,
@ADVANCED_BREP_SHAPE_REPRESENTATION,#900001);";
    let names = |ex: &Exchange, kind: &str| {
        let e = ex.get(all_of(ex, kind)[0]).unwrap();
        let ids = e.records()[0].params.iter().filter_map(Param::as_ref_id);
        ids.collect::<Vec<_>>()
    };
    let solid = |ex: &Exchange| all_of(ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];

    let was = Was::new(beside(&text, records));
    assert_eq!(was.nets.len(), 1);
    let (w, now) = was.again();
    assert_eq!((left(&w), w.nets.nets.len()), (vec![], 1));
    let usage = names(&now.ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    let rep = now.ex.get(usage[1]).unwrap();
    assert!(rep.has("SHAPE_REPRESENTATION"));
    let listed = Param::List(vec![Param::Ref(usage[2])]);
    assert_eq!(rep.records()[0].params[1], listed);
    let mapped = names(&now.ex, "REPRESENTATION_MAP");
    assert_eq!(mapped, [usage[2], solid(&now.ex)]);
    assert_eq!(now.nets.len(), 1);

    // A curve that something else names is read with its representation as a net beside that, and
    // writing both adds none.
    let was = Was::new(beside(
        &text,
        "#900001=PLANE('',#900002);
#900002=AXIS2_PLACEMENT_3D('',#900003,$,$);
#900003=CARTESIAN_POINT('',(1.,2.,3.));
#900010=REQUIREMENT_ASSIGNMENT('A','','',#900001);",
    ));
    assert_eq!(was.nets.len(), 1);
    let (_, now) = was.again();
    assert_eq!(now.nets.len(), 2);
    let (w, again) = now.again();
    assert_eq!(left(&w), []);
    assert_eq!(again.forms(), now.forms());
}

/// A requirement on each record of a composite tolerance, a size that establishes a datum and
/// the others: each is led to the entity that stands for the same, the `DATUM` of a datum and its
/// `DATUM_FEATURE` apart, and a frame below another by its place.
#[test]
fn each_entity_of_the_pmi_is_led_to_its_own() {
    let (body, mut pmi) = edition::plate();
    let position = pmi
        .tolerances
        .iter_mut()
        .find(|t| !t.lower.is_empty())
        .unwrap();
    let mut deeper = position.lower[0].clone();
    deeper.name = "F1.2".into();
    deeper.value_mm = 0.02;
    position.lower.push(deeper);
    let text = export(&[body], pmi).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let kinds = |e: &Instance| -> Vec<String> {
        let names = e.records().iter().map(|r| r.name.clone());
        names
            .filter(|n| {
                n.contains("DATUM") || n.contains("TOLERANCE") || n.contains("DIMENSIONAL_")
            })
            .collect()
    };
    let not = |n: &String| {
        let not = [
            "RELATIONSHIP",
            "REPRESENTATION",
            "SYSTEM",
            "COMPARTMENT",
            "ZONE",
            "PLUS",
            "VALUE",
            "REFERENCE_ELEMENT",
        ];
        !not.iter().any(|x| n.contains(x))
    };
    let on: Vec<u64> = ex
        .instances()
        .filter(|(_, e)| kinds(e).iter().any(not))
        .map(|(id, _)| id)
        .collect();
    let records = on
        .iter()
        .enumerate()
        .map(|(k, id)| format!("#{}=REQUIREMENT_ASSIGNED_OBJECT($,(#{id}));\n", 900_000 + k));
    let was = Was::new(beside(&text, &records.collect::<String>()));
    assert_eq!(was.nets.len(), on.len());
    let entities = was.nets.anchors().map(|a| match a.1 {
        Anchor::Pmi { record, entity, .. } => (record, entity),
        a => panic!("{a:?}"),
    });
    let entities: Vec<(Record, PmiEntity)> = entities.collect();
    assert_eq!(entities.len(), on.len());
    let of = |entity| entities.iter().filter(|e| e.1 == entity).count();
    assert_eq!((of(PmiEntity::Lower(0)), of(PmiEntity::Lower(1))), (1, 1));
    assert!(of(PmiEntity::Datum) >= 3, "{entities:?}");
    let (w, now) = was.again();
    assert_eq!(left(&w), []);
    assert_eq!(was.forms(), now.forms());
    // By the file itself, too: a record of the same kinds and the same name and value.
    let led = |was: &Was| -> Vec<Vec<String>> {
        let to = was.nets.iter().map(|n| was.ex.get(n.anchors()[0]).unwrap());
        to.map(|e| {
            let words = e.records().iter().flat_map(|r| &r.params);
            let words = words.filter_map(|p| p.as_str().map(str::to_owned));
            kinds(e).into_iter().chain(words).collect()
        })
        .collect()
    };
    assert_eq!(led(&was), led(&now));
}

/// A net on a PMI record goes with it: with one that does not write, and with one that the edition
/// named takes away.
#[test]
fn a_net_goes_with_its_pmi_record() {
    let (bodies, pmi) = every_kind();
    let text = export(&bodies, pmi).unwrap().into_parts().0.text;
    let was = Was::new(beside(
        &text,
        "#900001=REQUIREMENT_ASSIGNED_OBJECT($,(@FLATNESS_TOLERANCE));
#900002=REQUIREMENT_ASSIGNED_OBJECT($,(@PERPENDICULARITY_TOLERANCE));
#900003=REQUIREMENT_ASSIGNED_OBJECT($,(@DATUM));",
    ));
    let mut part = was.part();
    part.pmi.tolerances[0].value_mm = -1.0;
    let w = run(|cx| write(&[part], 0, &keeping(was.kept()), cx)).unwrap();
    let flatness = all_of(&was.ex, "FLATNESS_TOLERANCE")[0];
    let record = Record::Tolerance(0);
    let item = NewItem::Record { part: 0, record };
    let cause = NetCause::NotWritten {
        anchor: flatness,
        item,
    };
    assert_eq!(left(&w), [(net(0), cause)]);
    assert_eq!(w.nets.nets.len(), 2);
    // A tolerance is no datum.
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| match anchor {
        Anchor::Pmi { .. } => Some(item),
        _ => None,
    });
    let (w, _) = was.with(&keeping(kept));
    let datum = all_of(&was.ex, "DATUM")[0];
    assert_eq!(
        left(&w),
        [(
            net(2),
            NetCause::OtherKind {
                anchor: datum,
                item
            }
        )]
    );
}

/// The filter of a flatness, which no record holds, is said at the tolerance and goes along with it
/// as a net: into the next file, in the edition it needs, or into the list with the tolerance.
#[test]
fn the_filter_of_a_tolerance_goes_with_it() {
    let b = block([0.0; 3], SIZE);
    let top = on(0, Item::Face(plane(&b, 2, SIZE[2])));
    let pmi = Pmi {
        tolerances: vec![Tolerance::new(ToleranceKind::Flatness, 0.1, vec![top])],
        ..Pmi::default()
    };
    let text = export(std::slice::from_ref(&b), pmi)
        .unwrap()
        .into_parts()
        .0
        .text;
    let was = Was::new(beside(
        &text,
        "#900001=GPS_FILTRATION_SPECIFICATION(@FLATNESS_TOLERANCE,(#900002));
#900002=GPS_FILTER(GPS_FILTRATION_ENUMERATION(.GAUSSIAN.),(#900003));
#900003=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.8),@LENGTH_UNIT);",
    ));
    let said = |ex: &Exchange| {
        let read = read_pmi(ex);
        assert_eq!(read.skipped, []);
        assert_eq!(read.parts[0].pmi.tolerances.len(), 1);
        let filter = Loss::Filter {
            specification: all_of(ex, "GPS_FILTRATION_SPECIFICATION")[0],
            filter: Some(all_of(ex, "GPS_FILTER")[0]),
            word: "GAUSSIAN".into(),
            lengths_mm: vec![Some(0.8)],
        };
        let entity = all_of(ex, "FLATNESS_TOLERANCE")[0];
        assert_eq!(
            read.partial,
            [Partial {
                entity,
                lost: filter
            }]
        );
    };
    said(&was.ex);
    let (w, now) = was.again();
    assert_eq!(w.omitted, vec![]);
    let kinds = was.net(0).records().iter().map(|id| {
        let e = was.ex.get(*id).unwrap();
        if e.has("LENGTH_UNIT") {
            "a unit"
        } else {
            e.name()
        }
    });
    let kinds: BTreeSet<&str> = kinds.collect();
    let filter = ["GPS_FILTER", "GPS_FILTRATION_SPECIFICATION"];
    let value = ["LENGTH_MEASURE_WITH_UNIT", "a unit"];
    assert_eq!(kinds, filter.into_iter().chain(value).collect());
    assert_eq!((w.nets.nets.len(), w.nets.records), (1, 4));
    // Editions 2 and 3 have the entities, but not the word.
    assert_eq!(was.net(0).edition(), Some(Ap242Edition::Fourth));
    assert_eq!(w.edition, Ap242Edition::Fourth);
    said(&now.ex);
    assert_eq!(was.forms(), now.forms());
    // The others have no such filter: it is listed, and the tolerance is written.
    for edition in [
        Ap242Edition::First,
        Ap242Edition::Second,
        Ap242Edition::Third,
    ] {
        let (w, now) = was.with(&keeping(was.kept()).in_edition(edition));
        assert!(matches!(left(&w)[..], [(at, NetCause::Edition { .. })] if at == net(0)));
        assert_eq!(all_of(&now.ex, "GPS_FILTRATION_SPECIFICATION"), []);
        assert_eq!(all_of(&now.ex, "FLATNESS_TOLERANCE").len(), 1);
    }
    // Without its tolerance it is listed too.
    let mut part = was.part();
    part.pmi.tolerances[0].value_mm = -1.0;
    let w = run(|cx| write(&[part], 0, &keeping(was.kept()), cx)).unwrap();
    let anchor = all_of(&was.ex, "FLATNESS_TOLERANCE")[0];
    assert!(matches!(
        left(&w)[..],
        [(at, NetCause::NotWritten { anchor: a, .. })] if at == net(0) && a == anchor
    ));
}

/// The usage of a face names the representation that has the body of the face, a solid's or a
/// sheet's.
#[test]
fn a_representation_is_the_one_with_the_item() {
    let solid = block([0.0; 3], SIZE);
    let sheet = scx_make::sheet(
        &[rectangle(0.0, 0.0, 5.0, 6.0)],
        &at([0.0, 0.0, 50.0]),
        &mut PlainCx::new().cx(&doc()),
    );
    let sheet = sheet.unwrap().body;
    let bodies = [Body::new("Solid", &solid), Body::new("Sheet", &sheet)];
    let w = run(|cx| write_bodies("Both", &bodies, &WriteOptions::default(), cx)).unwrap();
    let text = w.into_parts().0.text;
    let usage = |n, rep, face| {
        format!("#{n}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#900001,@{rep},@ADVANCED_FACE.{face});\n")
    };
    let (solids, sheets) = (
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    );
    let was = Was::new(beside(
        &text,
        &format!(
            "#900001=SHAPE_ASPECT('both','',@PRODUCT_DEFINITION_SHAPE,.T.);
#900002=REQUIREMENT_ASSIGNED_OBJECT($,(#900001));
{}{}#900005=REQUIREMENT_ASSIGNED_OBJECT($,(@{sheets}));",
            usage(900_003, solids, 0),
            usage(900_004, sheets, 6),
        ),
    ));
    let (w, now) = was.again();
    assert_eq!(left(&w), []);
    let usages = all_of(&now.ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    let reps = usages
        .iter()
        .map(|id| now.ex.get(*id).unwrap().records()[0].params[3].clone());
    let own = [solids, sheets].map(|k| Param::Ref(all_of(&now.ex, k)[0]));
    assert_eq!(reps.collect::<Vec<_>>(), own);
    // With no item beside it, it is the one of the solids.
    let last = now.net(now.nets.len() - 1);
    let [on] = last.anchors()[..] else { panic!() };
    assert!(now.ex.get(on).unwrap().has(solids));
}

/// A net that names a layer, a list the import reads itself: nothing in the file is that list, and
/// the net says so.
#[test]
fn a_net_on_a_list_is_left_out() {
    let was = boxed(
        "#900001=PRESENTATION_LAYER_ASSIGNMENT('L','',(@ADVANCED_FACE));
#900002=ID_ATTRIBUTE('layer 7',#900001);",
    );
    assert_eq!(was.net(0).anchors(), [900_001]);
    let (w, _) = was.again();
    assert_eq!(left(&w), [(net(0), NetCause::List { anchor: 900_001 })]);
}

/// The seam of a whole sphere is not written but where a net needs it.
#[test]
fn a_net_on_a_spheres_seam_has_it_written() {
    let b = ball(&at([0.0; 3]), 5.0);
    let plain = written(&b, "Ball").into_parts().0.text;
    assert!(!plain.contains("=EDGE_CURVE("));
    let seam = b.edges().find(|e| e.ends()[0] != e.ends()[1]).unwrap().id();
    let nets = Was::new(beside(
        &box_file(),
        "#900001=REQUIREMENT_ASSIGNED_OBJECT($,(@EDGE_CURVE));",
    ));
    let item = NewItem::Edge {
        part: 0,
        body: 0,
        edge: seam,
    };
    let kept = KeptNets::new(Arc::clone(&nets.nets), |_| Some(item));
    let w = run(|cx| write_bodies("Ball", &[Body::new("Ball", &b)], &keeping(kept), cx)).unwrap();
    assert_eq!(left(&w), []);
    let now = Was::new(w.into_parts().0.exchange);
    let [on] = now.net(0).anchors()[..] else {
        panic!()
    };
    assert_eq!(now.nets.anchor(on).unwrap(), Anchor::Edge(on));
}

/// A mesh is an anchor like a body.
#[test]
fn a_mesh_is_led_to_its_own() {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let corners = vec![p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.), p(0., 0., 1.)];
    let sides = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let faces = sides.map(|t| scx_step::write::MeshFace::new(vec![t]));
    let mesh = scx_step::write::Mesh::new("Corner", corners, faces.to_vec());
    let b = block([10.0, 0.0, 0.0], SIZE);
    let bodies = [Body::new("Box", &b)];
    let opts = WriteOptions::default().with_meshes(vec![mesh]);
    let file = run(|cx| write_bodies("Both", &bodies, &opts, cx))
        .unwrap()
        .into_parts()
        .0;
    let solid = all_of(&file.exchange, "TESSELLATED_SOLID").len();
    let kind = ["TESSELLATED_SHELL", "TESSELLATED_SOLID"][solid];
    let ex = beside(
        &file.text,
        &format!(
            "#900001=REQUIREMENT_ASSIGNED_OBJECT($,(@{kind},@TESSELLATED_SHAPE_REPRESENTATION));"
        ),
    );
    let nets = nets::read(&ex, &ReadOptions::default(), &Limits::default()).unwrap();
    let kept = KeptNets::new(nets, |anchor| match anchor {
        Anchor::Mesh(_) => Some(NewItem::Mesh(0)),
        Anchor::Part { .. } => Some(NewItem::Part(0)),
        a => panic!("{a:?}"),
    });
    let w =
        run(|cx| write_bodies("Both", &bodies, &opts.clone().keeping(kept.clone()), cx)).unwrap();
    assert_eq!((left(&w), w.nets.nets.len()), (vec![], 1));
    let now = w.into_parts().0.exchange;
    let on = [kind, "TESSELLATED_SHAPE_REPRESENTATION"].map(|k| Param::Ref(all_of(&now, k)[0]));
    let object = all_of(&now, "REQUIREMENT_ASSIGNED_OBJECT")[0];
    assert_eq!(
        now.get(object).unwrap().records()[0].params[1],
        Param::List(on.to_vec())
    );
    // Without the mesh the net has nothing to be on.
    let w = run(|cx| write_bodies("Both", &bodies, &keeping(kept), cx)).unwrap();
    assert!(matches!(
        left(&w)[..],
        [(
            _,
            NetCause::NotWritten {
                item: NewItem::Mesh(0),
                ..
            }
        )]
    ));
}

/// A tree of a root with a use of `Under` twice and of `Other`, and the nets of its file: on a use
/// and its shape and placement (0), on a face of `Under` (1), on faces of both (2), on `Other`
/// alone (3).
fn tree() -> ([Brep; 2], Was) {
    let bodies = [block([0.0; 3], [1.0; 3]), block([0.0; 3], [2.0; 3])];
    let w = run(|cx| write(&tree_parts(&bodies), 0, &WriteOptions::default(), cx)).unwrap();
    let text = w.into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let of = |name: &str| {
        let tree = read(&ex, &ReadOptions::default()).unwrap().products;
        let definition = tree
            .parts
            .iter()
            .find(|p| p.name == name)
            .unwrap()
            .definition;
        format!("#{definition}")
    };
    let uses = all_of(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
    let shape = ex.instances().find(|(_, e)| {
        e.has("PRODUCT_DEFINITION_SHAPE") && e.records()[0].params[2] == Param::Ref(uses[1])
    });
    let placed = ex.instances().find(|(_, e)| {
        e.has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
            && e.records()[0].params[1] == Param::Ref(shape.unwrap().0)
    });
    let Param::Ref(placement) = placed.unwrap().1.records()[0].params[0] else {
        panic!()
    };
    let records = format!(
        "#900001=REQUIREMENT_ASSIGNED_OBJECT('use',(#{},#{},#{placement}));
#900002=REQUIREMENT_ASSIGNED_OBJECT('face',(@ADVANCED_FACE));
#900003=REQUIREMENT_ASSIGNED_OBJECT('faces',(@ADVANCED_FACE,@ADVANCED_FACE.6));
#900004=REQUIREMENT_ASSIGNED_OBJECT('other',({}));",
        uses[1],
        shape.unwrap().0,
        of("Other"),
    );
    (bodies, Was::new(beside(&text, &records)))
}

fn tree_parts(bodies: &[Brep; 2]) -> Vec<Part<'_>> {
    let [under, other] = bodies;
    let place = |part, x| Child::new(part, at([x, 0.0, 0.0]));
    let part = |name, body| Part {
        name,
        bodies: vec![Body::new(name, body)],
        ..Part::default()
    };
    let root = Part {
        name: "Top",
        children: vec![place(1, 0.0), place(1, 5.0), place(2, 10.0)],
        ..Part::default()
    };
    vec![root, part("Under", under), part("Other", other)]
}

/// What the anchors of [`tree`] are in [`tree_parts`].
fn tree_now(was: &Was, anchor: Anchor) -> Option<NewItem> {
    let tree = &was.imp.read.products;
    match anchor {
        Anchor::Part { definition, .. } => {
            let name = &tree.parts.iter().find(|p| p.definition == definition)?.name;
            let part = ["Top", "Under", "Other"].iter().position(|n| n == name)?;
            Some(NewItem::Part(part))
        }
        Anchor::Occurrence { usage, .. } => {
            let uses = tree.instances.iter().filter_map(|i| i.by.as_ref());
            let child = uses.map(|u| u.entity).position(|u| u == usage)?;
            Some(NewItem::Occurrence { part: 0, child })
        }
        anchor => match was.now(anchor)? {
            NewItem::Face { body, face, .. } => Some(NewItem::Face {
                part: 1 + body,
                body: 0,
                face,
            }),
            _ => None,
        },
    }
}

/// The parts of an assembly and the uses of one in another.
#[test]
fn the_nets_of_an_assembly_are_led_to_each_part() {
    let (bodies, was) = tree();
    // The faces of the bodies given, by where they are.
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| tree_now(&was, anchor));
    let built: Vec<Brep> = was.imp.built.iter().map(|b| b.body.clone()).collect();
    let built: [Brep; 2] = built.try_into().unwrap();
    assert_eq!(
        built.each_ref().map(|b| b.faces().count()),
        bodies.each_ref().map(|b| b.faces().count())
    );
    let w = run(|cx| write(&tree_parts(&built), 0, &keeping(kept.clone()), cx)).unwrap();
    assert_eq!((left(&w), w.nets.nets.len()), (vec![], 4));
    let now = Was::new(w.into_parts().0.exchange);
    let kinds = |was: &Was| -> Vec<Vec<String>> {
        let kind = |a: &u64| was.ex.get(*a).unwrap().records()[0].name.clone();
        let of = |net: &Net| net.anchors().iter().map(kind).collect();
        was.nets.iter().map(of).collect()
    };
    assert_eq!(kinds(&was), kinds(&now));
    let same = |was: &Was, net: usize| -> Vec<Option<NewItem>> {
        let anchors = was.net(net).anchors().iter();
        anchors
            .map(|a| tree_now(was, was.nets.anchor(*a).unwrap()))
            .collect()
    };
    let second = NewItem::Occurrence { part: 0, child: 1 };
    assert_eq!(same(&now, 0), [Some(second); 3]);
    assert_eq!(same(&now, 3), [Some(NewItem::Part(2))]);
    for net in [1, 2] {
        let told = |was: &Was| -> Vec<String> {
            was.net(net)
                .anchors()
                .iter()
                .map(|a| was.told(*a))
                .collect()
        };
        assert_eq!(told(&was), told(&now));
    }

    // With a file for each part, each net is in the one that has all its anchors, and one that no
    // file has whole is listed with the structure.
    let names = FileNames::of_parts("top.stp", &tree_parts(&built));
    let opts = keeping(kept);
    let files = run(|cx| write_files(&tree_parts(&built), 0, &names, &opts, cx)).unwrap();
    let in_file = |w: &Written| w.nets.nets.iter().map(|n| n.at.net).collect::<Vec<_>>();
    assert_eq!(in_file(&files.structure), [0]);
    let parts: Vec<_> = files
        .parts
        .iter()
        .map(|p| (p.part, in_file(&p.written)))
        .collect();
    assert_eq!(parts, [(1, vec![1]), (2, vec![3])]);
    let lost = left(&files.structure);
    assert!(
        matches!(lost[..], [(at, NetCause::NotWritten { .. })] if at == net(2)),
        "{lost:?}"
    );
    assert!(files.parts.iter().all(|p| left(&p.written).is_empty()));
    let plan = run(|cx| plan_files(&tree_parts(&built), 0, &names, &opts, cx)).unwrap();
    assert_eq!(left_of(&plan.structure.omitted), lost);
    let refused = opts.refusing_unwritable();
    let refused = run(|cx| write_files(&tree_parts(&built), 0, &names, &refused, cx)).unwrap_err();
    assert!(matches!(refused, WriteError::Net { at, .. } if at == net(2)));
}

/// Every reference in `ex` is to a record it has.
fn whole(ex: &Exchange) {
    fn refs(p: &Param, to: &mut Vec<u64>) {
        match p {
            Param::Ref(id) => to.push(*id),
            Param::List(l) => l.iter().for_each(|p| refs(p, to)),
            Param::Typed { value, .. } => refs(value, to),
            _ => {}
        }
    }
    for (id, e) in ex.instances() {
        let mut to = Vec::new();
        e.records()
            .iter()
            .flat_map(|r| &r.params)
            .for_each(|p| refs(p, &mut to));
        assert!(to.iter().all(|t| ex.get(*t).is_some()), "#{id}");
    }
}

/// Nets of random references, with some of their anchors gone: those left out are the ones with
/// such an anchor or a record that was missing, and the others read back as they were.
#[test]
fn random_nets_are_written_whole_or_not_at_all() {
    let mut seed = 5613_u64;
    let mut next = |below: u64| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (seed >> 33) % below
    };
    let text = box_file();
    let ex = parse(&text).unwrap().exchange;
    let faces = all_of(&ex, "ADVANCED_FACE");
    let (mut wrote, mut lost) = (0, 0);
    for _ in 0..150 {
        let count = 2 + next(40);
        let mut records = String::new();
        for i in 0..count {
            let mut to = || match next(10) {
                0 => faces[next(6) as usize],
                1 if next(4) == 0 => 900_999,
                _ => 900_000 + next(count),
            };
            let (a, b) = (to(), to());
            let record = match next(7) {
                0 => format!("REQUIREMENT_ASSIGNMENT('','',#{a},$)"),
                1 | 2 => "PERSON('',$,$,$,$,$)".to_owned(),
                3 => format!("SHAPE_ASPECT('',#{a},#{b},.T.)"),
                4 => format!("GROUP_RELATIONSHIP('','',#{a},#{b})"),
                5 => format!("REQUIREMENT_ASSIGNED_OBJECT(#{a},(#{b}))"),
                _ => format!("ID_ATTRIBUTE('',#{a})"),
            };
            records += &format!("#{}={record};\n", 900_000 + i);
        }
        let was = Was::new(beside(&text, &records));
        let gone = [faces[next(6) as usize], faces[next(6) as usize]];
        let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| {
            let there = !gone.iter().any(|f| anchor == Anchor::Face(*f));
            was.now(anchor).filter(|_| there)
        });
        let (w, now) = was.with(&keeping(kept));
        whole(&now.ex);
        let nets = was.nets.iter().enumerate();
        let (out, stay): (Vec<_>, Vec<_>) = nets.partition(|(_, n)| {
            !n.missing().is_empty() || n.anchors().iter().any(|a| gone.contains(a))
        });
        let at = |of: &[(usize, &Net)]| of.iter().map(|n| net(n.0)).collect::<Vec<_>>();
        assert_eq!(
            left(&w).into_iter().map(|l| l.0).collect::<Vec<_>>(),
            at(&out)
        );
        assert_eq!(
            w.nets.nets.iter().map(|n| n.at).collect::<Vec<_>>(),
            at(&stay)
        );
        // A record that one left out named is reported by itself, so the groups are others.
        let form = |was: &Was, net: &Net| was.form(net).split_off(1);
        let before: Vec<_> = stay.iter().map(|(_, n)| form(&was, n)).collect();
        let after: Vec<_> = now.nets.iter().map(|n| form(&now, n)).collect();
        assert_eq!(before, after, "{records}");
        wrote += stay.len();
        lost += out.len();
    }
    assert!(wrote > 200 && lost > 100, "{wrote} {lost}");
}

/// A face that was split in two: the net on it is left out and listed with that cause, and a
/// strict write refuses. The net on another face is written. The same item given twice is one.
#[test]
fn a_net_on_a_split_face_is_left_out_and_listed() {
    let was = boxed(&format!(
        "{}{}",
        requirement(90001, "@ADVANCED_FACE"),
        requirement(90002, "@ADVANCED_FACE.1"),
    ));
    let split = all_of(&was.ex, "ADVANCED_FACE")[0];
    let pieces = [0, 2].map(|k| NewItem::Face {
        part: 0,
        body: 0,
        face: was.imp.built[0].faces[k].1,
    });
    let with = |pieces: &[NewItem]| {
        let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| {
            if anchor == Anchor::Face(split) {
                pieces.to_vec()
            } else {
                was.now(anchor).into_iter().collect()
            }
        });
        keeping(kept)
    };
    let opts = with(&pieces);
    let (w, now) = was.with(&opts);
    let cause = NetCause::Split {
        anchor: split,
        items: 2,
    };
    assert_eq!(left(&w), [(net(0), cause)]);
    assert_eq!(now.forms(), was.forms()[1..]);
    let strict = opts.refusing_unwritable();
    let refused = run(|cx| write(&[was.part()], 0, &strict, cx)).unwrap_err();
    assert!(matches!(refused, WriteError::Net { at, cause: c } if at == net(0) && c == cause));
    assert_eq!(left(&was.with(&with(&[pieces[0]; 2])).0), []);
}

/// Two faces that were merged into one: both requirements are written, on it.
#[test]
fn both_nets_on_a_merged_face_are_written() {
    let was = boxed(&format!(
        "{}{}",
        requirement(90001, "@ADVANCED_FACE"),
        requirement(90002, "@ADVANCED_FACE.1"),
    ));
    let one = NewItem::Face {
        part: 0,
        body: 0,
        face: was.imp.built[0].faces[3].1,
    };
    let kept = KeptNets::new(Arc::clone(&was.nets), |anchor| match anchor {
        Anchor::Face(_) => Some(one),
        anchor => was.now(anchor),
    });
    let (w, now) = was.with(&keeping(kept));
    assert_eq!(w.omitted, vec![]);
    let usages = all_of(&now.ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    let face = all_of(&now.ex, "ADVANCED_FACE")[3];
    let on = usages.iter().map(|u| now.ex.get(*u).unwrap());
    let on: Vec<_> = on.map(|e| e.records()[0].params[4].clone()).collect();
    assert_eq!(on, [Param::Ref(face), Param::Ref(face)]);
}

/// Two files that use the same entity ids for other things, in one write: each net is led by its
/// own file's anchors. And the same write twice gives the same bytes.
#[test]
fn two_files_with_the_same_ids_are_kept_apart() {
    let first = boxed(&requirement(90001, "@ADVANCED_FACE"));
    let second = boxed(&requirement(90001, "@ADVANCED_FACE.4").replace("flat", "round"));
    assert_ne!(first.nets.file(), second.nets.file());
    assert_eq!(first.net(0).records(), second.net(0).records());
    let opts = keeping(first.kept()).keeping(second.kept());
    let (w, now) = first.with(&opts);
    assert_eq!(w.omitted, vec![]);
    let at: Vec<_> = w.nets.nets.iter().map(|n| (n.at.kept, n.at.net)).collect();
    assert_eq!(at, [(0, 0), (1, 0)]);
    assert_eq!(now.forms(), [first.forms(), second.forms()].concat());
    let faces = all_of(&now.ex, "ADVANCED_FACE");
    let usages = all_of(&now.ex, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    let on = usages.iter().map(|u| now.ex.get(*u).unwrap());
    let on: Vec<_> = on.map(|e| e.records()[0].params[4].clone()).collect();
    assert_eq!(on, [Param::Ref(faces[0]), Param::Ref(faces[4])]);
    let text = |w: Written| w.into_parts().0.text;
    assert_eq!(text(first.with(&opts).0), text(w));
}

/// A shape aspect that a tolerance is on is a record of a net too. The new tolerance has an aspect
/// of its own, which is listed, in the plan as well, and refuses a strict write.
#[test]
fn a_record_that_lost_what_named_it_is_listed() {
    let (bodies, pmi) = every_kind();
    let text = export(&bodies, pmi).unwrap().into_parts().0.text;
    let ex = parse(&text).unwrap().exchange;
    let flat = all_of(&ex, "FLATNESS_TOLERANCE")[0];
    let aspect = ex.get(flat).unwrap().records().iter();
    let aspect = aspect.flat_map(|r| &r.params).filter_map(Param::as_ref_id);
    let aspect = aspect
        .into_iter()
        .find(|id| ex.get(*id).unwrap().has("SHAPE_ASPECT"))
        .unwrap();
    let was = Was::new(beside(
        &text,
        &format!("#900001=REQUIREMENT_ASSIGNED_OBJECT($,(#{aspect}));"),
    ));
    let opts = keeping(was.kept());
    let w = run(|cx| write(&[was.part()], 0, &opts, cx)).unwrap();
    assert_eq!((left(&w), w.nets.nets.len()), (vec![], 1));
    let lost = |omitted: &[(usize, Omitted)]| -> Vec<(u64, u64)> {
        let lost = omitted.iter().filter_map(|(_, o)| match o {
            Omitted::Unnamed(u) => Some((u.record, u.by)),
            _ => None,
        });
        lost.collect()
    };
    assert!(
        lost(&w.omitted).contains(&(aspect, flat)),
        "{:?}",
        w.omitted
    );
    let planned = run(|cx| plan(&[was.part()], 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);
    let strict = opts.refusing_unwritable();
    let refused = run(|cx| write(&[was.part()], 0, &strict, cx)).unwrap_err();
    assert!(matches!(refused, WriteError::Unnamed(_)), "{refused:?}");
}

/// Two parts with a mesh each, in files of their own: a net on a mesh is led to that mesh, though
/// each file counts its meshes from 0.
#[test]
fn a_net_on_a_mesh_goes_to_that_mesh_in_the_file_of_its_part() {
    let corner = |name: &str, size: f64, part: usize| {
        let p = |x: f64, y: f64, z: f64| Point3::new(x * size, y * size, z * size);
        let corners = vec![p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.), p(0., 0., 1.)];
        let sides = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
        let faces = sides.map(|t| scx_step::write::MeshFace::new(vec![t]));
        let mut mesh = scx_step::write::Mesh::new(name, corners, faces.to_vec());
        mesh.part = part;
        mesh
    };
    let bodies = [block([0.0; 3], [1.0; 3]), block([0.0; 3], [2.0; 3])];
    let meshes = vec![corner("small", 1.0, 1), corner("large", 3.0, 2)];
    let plain = WriteOptions::default()
        .without_validation()
        .with_meshes(meshes);
    let file = run(|cx| write(&tree_parts(&bodies), 0, &plain, cx)).unwrap();
    let solids: Vec<u64> = file.meshes.iter().map(|m| m.1).collect();
    assert_eq!(solids.len(), 2);
    let on = |n: u64, mesh: u64| format!("#{n}=REQUIREMENT_ASSIGNED_OBJECT('{n}',(#{mesh}));\n");
    let records = on(900_001, solids[0]) + &on(900_002, solids[1]);
    let ex = beside(&file.into_parts().0.text, &records);
    let nets = nets::read(&ex, &ReadOptions::default(), &Limits::default()).unwrap();
    let kept = KeptNets::new(nets, |anchor| match anchor {
        Anchor::Mesh(id) => solids.iter().position(|s| *s == id).map(NewItem::Mesh),
        a => panic!("{a:?}"),
    });
    let names = FileNames::of_parts("top.stp", &tree_parts(&bodies));
    let opts = plain.keeping(kept);
    let files = run(|cx| write_files(&tree_parts(&bodies), 0, &names, &opts, cx)).unwrap();
    assert_eq!(left(&files.structure), []);
    assert_eq!(files.parts.len(), 2);
    for (k, p) in files.parts.iter().enumerate() {
        assert_eq!(left(&p.written), []);
        let at: Vec<_> = p.written.nets.nets.iter().map(|n| n.at).collect();
        assert_eq!(at, [net(k)]);
        let [(mesh, solid)] = p.written.meshes[..] else {
            panic!()
        };
        assert_eq!(mesh, k);
        let ex = p.written.clone().into_parts().0.exchange;
        let object = ex
            .get(all_of(&ex, "REQUIREMENT_ASSIGNED_OBJECT")[0])
            .unwrap();
        let on = Param::List(vec![Param::Ref(solid)]);
        assert_eq!(object.records()[0].params[1], on);
        whole(&ex);
    }
}

/// Texts that someone changed and gave the right check value: what they say is refused, or what is
/// written of it leads nowhere that is not in the file.
#[test]
fn a_forged_text_leads_nowhere() {
    let was = boxed(&requirement(90001, "@ADVANCED_FACE"));
    let text = was.nets.to_text().unwrap();
    let mut rng = scx_base::hash::Rng::new(603);
    let mut below = |n: usize| (rng.next_u64() % n as u64) as usize;
    let ids: Vec<(usize, usize)> = text
        .match_indices('#')
        .map(|(at, _)| {
            let digits = text[at + 1..].bytes().take_while(u8::is_ascii_digit);
            (at + 1, at + 1 + digits.count())
        })
        .collect();
    let (mut read, mut wrote) = (0, 0);
    for _ in 0..400 {
        // One id in place of another.
        let ((a, b), (c, d)) = (ids[below(ids.len())], ids[below(ids.len())]);
        let forged = sealed(&format!("{}{}{}", &text[..a], &text[c..d], &text[b..]));
        let Ok(nets) = Nets::from_text(&forged, Nets::text_limits()) else {
            continue;
        };
        read += 1;
        let kept = KeptNets::new(nets, |anchor| was.now(anchor));
        let w = run(|cx| write(&[was.part()], 0, &keeping(kept), cx)).unwrap();
        wrote += w.nets.nets.len();
        whole(&w.into_parts().0.exchange);
    }
    assert!(read > 20 && read < 380 && wrote > 0, "{read} {wrote}");
}

/// The anchors are those of a default import. One with no budget does not make a curve that is an
/// anchor: the net on it, which has no copy of the curve, is listed, and refuses a strict write.
#[test]
fn a_net_on_a_curve_that_an_import_did_not_make_is_listed() {
    let records = format!(
        "{}#900101=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#900103),\
@GEOMETRIC_REPRESENTATION_CONTEXT);
#900102=SHAPE_REPRESENTATION_RELATIONSHIP('','',@ADVANCED_BREP_SHAPE_REPRESENTATION,#900101);
#900103=GEOMETRIC_CURVE_SET('',(#900104));
#900104=TRIMMED_CURVE('',#900105,(#900106),(#900108),.T.,.CARTESIAN.);
#900105=B_SPLINE_CURVE_WITH_KNOTS('',2,(#900106,#900107,#900108),.UNSPECIFIED.,.F.,.F.,(3,3),\
(0.,1.),.UNSPECIFIED.);
#900106=CARTESIAN_POINT('',(0.,0.,0.));
#900107=CARTESIAN_POINT('',(1.,0.,0.));
#900108=CARTESIAN_POINT('',(1.,1.,0.));",
        requirement(90001, "#900104")
    );
    let was = boxed(&records);
    assert_eq!(was.nets.anchor(900_104), Some(Anchor::Curves(900_104)));
    assert!(was.nets.low_level().get(900_104).is_none());
    let made = |settings: Settings| {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::default());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let import = import(&was.ex, &ReadOptions::default(), &mut cx).unwrap();
        import.curves.iter().map(|s| s.curves.len()).sum::<usize>()
    };
    assert_eq!(made(Settings::new()), 1);
    assert_eq!(made(Settings::new().with_budget(0)), 0);
    let opts = keeping(was.kept());
    let (w, _) = was.with(&opts);
    let cause = NetCause::NoItem { anchor: 900_104 };
    assert_eq!(left(&w), [(net(0), cause)]);
    let strict = opts.refusing_unwritable();
    let refused = run(|cx| write(&[was.part()], 0, &strict, cx)).unwrap_err();
    assert!(matches!(refused, WriteError::Net { cause: c, .. } if c == cause));
}
