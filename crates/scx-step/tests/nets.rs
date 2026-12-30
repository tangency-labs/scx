// Written for solidcorex (scx#561). Apache-2.0.
//! The unused records of a file as nets with anchors (`scx_step::nets`). The truths are the
//! records each test writes; the face and the edge are those of the block's own file.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::hash::Hasher;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::protocol::Ap242Edition;
use scx_p21::{Exchange, parse, write};
use scx_step::nets::{
    self, Anchor, FileId, Limit, Limits, LoadError, Net, Nets, PartRecord, PmiEntity, UseRecord,
};
use scx_step::pmi::Record;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ImportWarning, ReadOptions, read};

/// A block's file as the crate writes it.
fn block() -> String {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = scx_make::block(&at, [40.0, 24.0, 10.0].map(Length::from_mm), &mut cx)
        .unwrap()
        .body;
    let bodies = [Body::new("part", &block)];
    let written = write_bodies("part", &bodies, &WriteOptions::default(), &mut cx).unwrap();
    written.into_parts().0.text
}

fn exchange(text: &str) -> Exchange {
    parse(text).unwrap().exchange
}

/// The ids of the records of `ex` of one kind.
fn ids(ex: &Exchange, kind: &str) -> Vec<u64> {
    let all = ex.instances().filter(|(_, e)| e.has(kind));
    all.map(|(id, _)| id).collect()
}

/// A block's file with records beside it. In these, `@face`, `@other` (another face), `@edge`,
/// `@body`, `@rep`, `@shape`, `@definition`, `@product` and `@context` are the block's.
fn beside(records: &str) -> Exchange {
    let text = block();
    let ex = exchange(&text);
    let mut records = records.to_owned();
    for (name, kind, at) in [
        ("@face", "ADVANCED_FACE", 0),
        ("@other", "ADVANCED_FACE", 1),
        ("@edge", "EDGE_CURVE", 0),
        ("@body", "MANIFOLD_SOLID_BREP", 0),
        ("@rep", "ADVANCED_BREP_SHAPE_REPRESENTATION", 0),
        ("@shape", "PRODUCT_DEFINITION_SHAPE", 0),
        ("@definition", "PRODUCT_DEFINITION", 0),
        ("@product", "PRODUCT", 0),
        ("@context", "GEOMETRIC_REPRESENTATION_CONTEXT", 0),
    ] {
        records = records.replace(name, &format!("#{}", ids(&ex, kind)[at]));
    }
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    exchange(&format!("{data}{records}\nENDSEC;{end}"))
}

/// The nets of `ex`, which hold what the report counts and nothing twice.
fn nets(ex: &Exchange) -> Nets {
    let nets = nets::read(ex, &ReadOptions::default(), &Limits::default()).unwrap();
    consistent(ex, &nets);
    assert!(nets.left_out().is_empty());
    let reported = read(ex, &ReadOptions::default()).unwrap().report;
    let reported: Vec<_> = (reported.warnings.iter())
        .filter_map(|w| match w {
            ImportWarning::Unused { what, count, first } => Some((what.as_str(), *count, *first)),
            _ => None,
        })
        .collect();
    let counts = reported.iter().map(|(_, count, _)| count).sum();
    assert_eq!(nets.reported(), counts);
    let held = |id: &u64| nets.low_level().get(*id).is_some();
    assert!(reported.iter().all(|(_, _, first)| held(first)));
    let reported = reported.iter().map(|(what, _, _)| *what);
    let what = nets.iter().flat_map(Net::what);
    assert_eq!(
        what.collect::<BTreeSet<_>>(),
        reported.collect::<BTreeSet<_>>()
    );
    nets
}

/// Each net has the records it lists, as the file has them, and every reference from one of them
/// ends in the net, at one of its anchors or at a record it says is missing. Saved, they are read
/// again as they are.
fn consistent(ex: &Exchange, nets: &Nets) {
    assert_eq!(&again(nets), nets);
    let mut given = BTreeSet::new();
    for net in nets {
        assert!(net.records().contains(&net.root()));
        for list in [net.records(), net.anchors(), net.missing()] {
            assert!(list.windows(2).all(|w| w[0] < w[1]));
        }
        let mut named = BTreeSet::new();
        for id in net.records() {
            let record = nets.low_level().get(*id).unwrap();
            assert_eq!(Some(record), ex.get(*id));
            named.extend(refs(&format!("{record:?}")));
        }
        let own: BTreeSet<u64> = net.records().iter().copied().collect();
        let ends: BTreeSet<u64> = net.anchors().iter().chain(net.missing()).copied().collect();
        assert!(own.is_disjoint(&ends));
        assert_eq!(
            named.difference(&own).copied().collect::<BTreeSet<_>>(),
            ends
        );
        assert!(net.anchors().iter().all(|a| nets.anchor(*a).is_some()));
        assert!(net.missing().iter().all(|a| ex.get(*a).is_none()));
        given.extend(own);
    }
    assert_eq!(given.len(), nets.records());
    for record in &given {
        let by = nets.named_by(*record).iter();
        assert!(by.into_iter().all(|l| nets.anchor(*l).is_some()));
    }
    // A net is not within another.
    let roots: BTreeSet<u64> = nets.iter().map(|n| n.root()).collect();
    for net in nets {
        let within = net.records().iter().filter(|r| roots.contains(r));
        assert_eq!(within.collect::<Vec<_>>(), [&net.root()]);
    }
}

/// `nets` saved and read again.
fn again(nets: &Nets) -> Nets {
    load(&nets.to_text().unwrap()).unwrap()
}

fn load(text: &str) -> Result<Nets, LoadError> {
    Nets::from_text(text, Nets::text_limits())
}

/// The text `text` of saved nets with the check value of what it says now.
fn sealed(text: &str) -> String {
    let body = text.split_once('\n').map_or("", |t| t.1);
    let mut to = scx_base::hash::FixedHasher::default();
    body.lines().for_each(|line| to.write(line.as_bytes()));
    format!("SCX-STEP-NETS 1 {:016X}\n{body}", to.finish())
}

/// The ids in the debug form of a record: `Ref(12)`.
fn refs(record: &str) -> Vec<u64> {
    let ids = record.split("Ref(").skip(1);
    ids.map(|r| r.split(')').next().unwrap().parse().unwrap())
        .collect()
}

fn all(nets: &Nets) -> Vec<&Net> {
    nets.iter().collect()
}

fn words(net: &Net) -> Vec<&str> {
    net.what().collect()
}

fn roots(nets: &Nets) -> Vec<u64> {
    nets.iter().map(|n| n.root()).collect()
}

/// The faces, edges and vertices a net ends at.
fn items(nets: &Nets, net: &Net) -> Vec<Anchor> {
    let anchors = net.anchors().iter().map(|a| nets.anchor(*a).unwrap());
    anchors
        .filter(|a| matches!(a, Anchor::Face(_) | Anchor::Edge(_) | Anchor::Vertex(_)))
        .collect()
}

/// A requirement `#n0` on a face, with the records `#n1` to `#n3` that say so. The report counts
/// it by `#n1`, which holds the first.
fn requirement(n: u64, face: &str) -> String {
    format!(
        "#{n}0=REQUIREMENT_ASSIGNMENT('R{n}','flat within 0.1','','');
#{n}1=REQUIREMENT_ASSIGNED_OBJECT(#{n}0,(#{n}2));
#{n}2=SHAPE_ASPECT('','',@shape,.T.);
#{n}3=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{n}2,@rep,{face});
"
    )
}

/// The table of scx#561: a box with one requirement on one face is one net that ends at the face.
#[test]
fn a_requirement_on_a_face_is_one_net() {
    let ex = beside(&requirement(90001, "@face"));
    let nets = nets(&ex);
    assert_eq!(roots(&nets), [900_011]);
    let net = all(&nets)[0];
    assert_eq!(words(net), ["requirements and evidence"]);
    assert_eq!(net.records(), [900_010, 900_011, 900_012, 900_013]);
    let face = ids(&ex, "ADVANCED_FACE")[0];
    assert_eq!(items(&nets, net), [Anchor::Face(face)]);
    // The aspect names the part's shape and the usage its representation, so these two are anchors
    // as well.
    let definition = ids(&ex, "PRODUCT_DEFINITION")[0];
    let shape = ids(&ex, "PRODUCT_DEFINITION_SHAPE")[0];
    let representation = ids(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let part = |record| Anchor::Part { definition, record };
    assert_eq!(nets.anchors().count(), 3);
    assert_eq!(nets.anchor(shape).unwrap(), part(PartRecord::Shape));
    assert_eq!(
        nets.anchor(representation).unwrap(),
        part(PartRecord::Representation)
    );
    assert_eq!(net.edition(), Some(Ap242Edition::First));
    assert!(net.missing().is_empty() && net.records().iter().all(|r| nets.named_by(*r).is_empty()));
    let said = nets.to_string();
    assert!(
        said.contains("1 net(s)") && said.contains("neither interpreted"),
        "{said}"
    );
}

/// The table of scx#561: two requirements that share a person are two nets, and the person is
/// there once.
#[test]
fn what_two_nets_share_is_given_once() {
    let ex = beside(&format!(
        "{}{}#900031=PERSON('p','Doe','Jo',$,$,$);
#900032=ORGANIZATION('o','Works','');
#900033=PERSON_AND_ORGANIZATION(#900031,#900032);
#900034=PERSON_AND_ORGANIZATION_ROLE('creator');
#900035=APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT(#900033,#900034,(#900010));
#900036=APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT(#900033,#900034,(#900020));
#900037=PERSONAL_ADDRESS($,$,$,$,$,$,$,$,$,$,'jo','',(#900031),$);",
        requirement(90001, "@face"),
        requirement(90002, "@other"),
    ));
    let nets = nets(&ex);
    assert_eq!(roots(&nets), [900_011, 900_021]);
    let shared = [900_031, 900_032, 900_033, 900_034, 900_037];
    let what = ["requirements and evidence", "administrative data"];
    for (net, own) in nets.iter().zip([
        [900_010, 900_011, 900_012, 900_013, 900_035],
        [900_020, 900_021, 900_022, 900_023, 900_036],
    ]) {
        let all: BTreeSet<u64> = own.into_iter().chain(shared).collect();
        assert_eq!(net.records(), all.into_iter().collect::<Vec<_>>());
        assert_eq!(words(net), what);
    }
    let faces = &ids(&ex, "ADVANCED_FACE")[..2];
    assert_eq!(items(&nets, all(&nets)[0]), [Anchor::Face(faces[0])]);
    assert_eq!(items(&nets, all(&nets)[1]), [Anchor::Face(faces[1])]);
    assert_eq!(nets.records(), 15);
}

/// Two requirements on one shape aspect are two nets, and the aspect is in both.
#[test]
fn two_requirements_on_one_aspect_are_two_nets() {
    let ex = beside(&format!(
        "{}#900020=REQUIREMENT_ASSIGNMENT('R2','','','');
#900021=REQUIREMENT_ASSIGNED_OBJECT(#900020,(#900012));",
        requirement(90001, "@face"),
    ));
    let nets = nets(&ex);
    assert_eq!(roots(&nets), [900_011, 900_021]);
    assert_eq!(
        all(&nets)[1].records(),
        [900_012, 900_013, 900_020, 900_021]
    );
}

/// The table of scx#561: a record that refers to itself, and a loop of 1000.
#[test]
fn a_loop_is_one_net() {
    let nets_of = |records: &str| nets(&beside(records));
    let own = nets_of("#900001=REQUIREMENT_ASSIGNMENT(#900001,'','','');");
    assert_eq!(roots(&own), [900_001]);
    assert_eq!(all(&own)[0].records(), [900_001]);
    let ring: String = (0..1000)
        .map(|i| {
            let next = 900_000 + (i + 1) % 1000;
            format!(
                "#{}=REQUIREMENT_ASSIGNMENT(#{next},'','','');\n",
                900_000 + i
            )
        })
        .collect();
    let ring = nets_of(&ring);
    assert_eq!(roots(&ring), [900_000]);
    assert_eq!(all(&ring)[0].records().len(), 1000);
    // What leads into the ring holds it, wherever the numbers stand.
    let led = nets_of(
        "#900001=REQUIREMENT_ASSIGNMENT(#900002,'','','');
#900002=REQUIREMENT_ASSIGNMENT(#900001,'','','');
#900003=REQUIREMENT_ASSIGNMENT(#900002,'','','');",
    );
    assert_eq!(roots(&led), [900_003]);
}

/// The table of scx#561: a file with 1,000,000 unused records. The nets given keep to the limits,
/// and with those left out they are all.
#[test]
fn a_million_unused_records_keep_to_the_limits() {
    let records = |count: u64| -> String {
        let one = |i| format!("#{i}=REQUIREMENT_ASSIGNMENT('R','','',@definition);\n");
        (1_000_000..1_000_000 + count).map(one).collect()
    };
    let of = |ex: &Exchange, count: u64, limits: Limits| {
        let nets = nets::read(ex, &ReadOptions::default(), &limits).unwrap();
        assert_eq!((nets.len() + nets.left_out().len()) as u64, count);
        assert_eq!(nets.records(), nets.len());
        let all = roots(&nets).into_iter();
        let all = all.chain(nets.left_out().iter().map(|l| l.root));
        assert!(all.eq(1_000_000..1_000_000 + count));
        let over: Vec<Limit> = nets.left_out().iter().map(|l| l.over).collect();
        assert!(over.windows(2).all(|w| w[0] == w[1]));
        (nets.len(), over.first().copied())
    };
    let limits = Limits::default();
    let ex = beside(&records(1_000_000));
    assert_eq!(of(&ex, 1_000_000, limits), (100_000, Some(Limit::Nets)));
    drop(ex);
    let count = 10_000;
    let ex = beside(&records(count));
    assert_eq!(of(&ex, count, limits), (10_000, None));
    let records = 5000;
    let few = Limits { records, ..limits };
    assert_eq!(of(&ex, count, few), (5000, Some(Limit::Records)));
    // Each has 22 bytes of name, 1 of text and 8 for the reference.
    let bytes = 31 * 7000 + 30;
    let small = Limits { bytes, ..limits };
    assert_eq!(of(&ex, count, small), (7000, Some(Limit::Bytes)));
    let none = Limits { nets: 0, ..limits };
    assert_eq!(of(&ex, count, none), (0, Some(Limit::Nets)));
}

/// A net that does not fit is left out, and the next one that does is given.
#[test]
fn a_net_over_a_limit_does_not_end_the_others() {
    let mut records: String = (1..100)
        .map(|i| format!("#{}=PERSON('p',$,$,$,$,$);\n", 900_100 + i))
        .collect();
    let persons: Vec<_> = (1..100).map(|i| format!("#{}", 900_100 + i)).collect();
    records += &format!("#900100=PERSONAL_ADDRESS($,({}));\n", persons.join(","));
    records += "#900200=REQUIREMENT_ASSIGNMENT('R','','',@definition);";
    let limits = Limits {
        records: 50,
        ..Limits::default()
    };
    let nets = nets::read(&beside(&records), &ReadOptions::default(), &limits).unwrap();
    assert_eq!(roots(&nets), [900_200]);
    let left: Vec<_> = nets.left_out().iter().map(|l| (l.root, l.over)).collect();
    assert_eq!(left, [(900_100, Limit::Records)]);
}

/// What many nets share counts for each of them, its records and its values: the work ends at the
/// limit and not at the product of the two.
#[test]
fn what_many_nets_share_counts_each_time() {
    let given = |shared: &str| {
        let mut records = shared.to_owned();
        for i in 0..1000 {
            records += &format!(
                "#{}=REQUIREMENT_ASSIGNMENT('','',#900001,$);\n",
                950_000 + i
            );
        }
        let nets = nets::read(
            &beside(&records),
            &ReadOptions::default(),
            &Limits::default(),
        );
        let nets = nets.unwrap();
        assert_eq!(nets.len() + nets.left_out().len(), 1000);
        assert!(nets.left_out().iter().all(|l| l.over == Limit::Records));
        nets.len()
    };
    // A chain of 5000 records, and one record that has 100,000 references or as many values that
    // refer to nothing.
    let aspect = |i| format!("#{}=SHAPE_ASPECT('','',#{},.T.);\n", i, i + 1);
    let chain: String = (900_001..905_000).map(aspect).collect();
    let end = "#905000=PERSON('',$,$,$,$,$);\n";
    assert_eq!(given(&format!("{chain}{end}")), 199);
    for value in ["@face", "$"] {
        let values = vec![value; 100_000].join(",");
        let person = format!("#900001=PERSON('',$,$,({values}),$,$);\n");
        assert_eq!(given(&person), 160);
    }
}

/// The table of scx#561: a file that scx wrote has no nets.
#[test]
fn a_file_that_scx_wrote_has_none() {
    for text in [&block(), include_str!("data/plate_pmi.step")] {
        let nets = nets(&exchange(text));
        assert!(nets.is_empty() && nets.records() == 0 && nets.anchors().count() == 0);
        assert_eq!((nets.reported(), nets.bytes()), (0, 0));
        assert_eq!(nets.source(), nets::Source::default());
    }
}

/// The records of the nets are an exchange: written and read again they are the same.
#[test]
fn the_records_can_be_written() {
    let ex = beside(&requirement(90001, "@face"));
    let nets = nets(&ex);
    assert_eq!(nets.low_level().header, ex.header);
    let text = write(nets.low_level()).unwrap();
    assert_eq!(exchange(&text), *nets.low_level());
}

/// A document of a part, approved: the assignment is about the part and the root, the approval of
/// the document goes with it.
#[test]
fn a_document_on_a_part_is_one_net() {
    let ex = beside(
        "#900001=DOCUMENT('d','Spec','',#900002);
#900002=DOCUMENT_TYPE('specification');
#900003=APPLIED_DOCUMENT_REFERENCE(#900001,'',(@definition));
#900004=APPROVAL(#900005,'');
#900005=APPROVAL_STATUS('approved');
#900006=APPLIED_APPROVAL_ASSIGNMENT(#900004,(#900001));
#900007=APPROVAL_DATE_TIME(#900008,#900004);
#900008=CALENDAR_DATE(2026,1,2);",
    );
    let nets = nets(&ex);
    let [net] = all(&nets)[..] else { panic!() };
    assert_eq!(net.records(), (900_001..=900_008).collect::<Vec<_>>());
    assert_eq!(words(net), ["documents", "administrative data"]);
    let definition = ids(&ex, "PRODUCT_DEFINITION")[0];
    assert_eq!(net.anchors(), [definition]);
}

/// A free surface in the representation of a part: the representation is an anchor that the surface
/// does not name, and so are the layer and the list of what is hidden.
#[test]
fn a_list_that_names_a_net_is_told() {
    let text = write(&beside(
        "#900001=PLANE('',#900002);
#900002=AXIS2_PLACEMENT_3D('',#900003,$,$);
#900003=CARTESIAN_POINT('',(0.,0.,0.));
#900004=STYLED_ITEM('',(),#900001);
#900005=PRESENTATION_LAYER_ASSIGNMENT('L','',(#900001,@face));
#900006=INVISIBILITY((#900004));
#900007=SHAPE_REPRESENTATION('',(#900001),@context);
#900008=SHAPE_REPRESENTATION_RELATIONSHIP('','',@rep,#900007);",
    ))
    .unwrap();
    let ex = exchange(&text);
    let nets = nets(&ex);
    // The representation is no part's own: it is a record like the others and holds the surface.
    let [net] = all(&nets)[..] else {
        panic!("{nets}")
    };
    assert_eq!(net.root(), 900_008);
    assert_eq!(words(net), ["surfaces"]);
    let named = |id| nets.named_by(id);
    assert_eq!(
        [900_001, 900_002, 900_004].map(named),
        [&[900_005][..], &[], &[900_006]]
    );
    assert_eq!(nets.anchor(900_005).unwrap(), Anchor::List);
    // In the part's own representation it is the root.
    let rep = ids(&ex, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let body = ids(&ex, "MANIFOLD_SOLID_BREP")[0];
    let text: String = text
        .replacen(&format!("(#{body},"), &format!("(#900001,#{body},"), 1)
        .lines()
        .filter(|l| !l.starts_with("#900007=") && !l.starts_with("#900008="))
        .map(|l| format!("{l}\n"))
        .collect();
    let ex = exchange(&text);
    let nets = nets_of(&ex);
    assert_eq!(roots(&nets), [900_001]);
    assert_eq!(
        all(&nets)[0].records(),
        (900_001..=900_004).collect::<Vec<_>>()
    );
    assert_eq!(nets.named_by(900_001), [rep, 900_005]);
    let record = PartRecord::Representation;
    assert!(matches!(nets.anchor(rep).unwrap(), Anchor::Part { record: r, .. } if r == record));
}

fn nets_of(ex: &Exchange) -> Nets {
    nets::read(ex, &ReadOptions::default(), &Limits::default()).unwrap()
}

/// A record that names one the file does not have says so.
#[test]
fn a_missing_record_is_told() {
    let nets = nets(&beside(
        "#900001=REQUIREMENT_ASSIGNED_OBJECT(#900002,(#900003,@shape));",
    ));
    assert_eq!(all(&nets)[0].missing(), [900_002, 900_003]);
    assert_eq!(all(&nets)[0].anchors().len(), 1);
}

/// The lowest edition that has every entity type of a net.
#[test]
fn a_net_states_its_edition() {
    let edition = |records: &str| {
        let nets = nets(&beside(records));
        assert_eq!(nets.len(), 1, "{nets}");
        all(&nets)[0].edition()
    };
    let requirement = "#900001=REQUIREMENT_ASSIGNMENT('R','','',#900002);";
    let with = |record: &str| edition(&format!("{requirement}\n#900002={record};"));
    assert_eq!(edition(requirement), Some(Ap242Edition::First));
    assert_eq!(with("PERSON('',$,$,$,$,$)"), Some(Ap242Edition::First));
    for (record, first) in [
        (
            "DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER()",
            Ap242Edition::Second,
        ),
        ("AUXILIARY_LEADER_LINE()", Ap242Edition::Third),
        ("V4_UUID_ATTRIBUTE()", Ap242Edition::Fourth),
    ] {
        assert_eq!(with(record), Some(first), "{record}");
    }
    // No edition after the third has a SEAM_EDGE, and none before the fourth a UUID.
    assert_eq!(with("(SEAM_EDGE()V4_UUID_ATTRIBUTE())"), None);
    assert_eq!(with("SEAM_EDGE()"), Some(Ap242Edition::Second));
    // The sender's own.
    assert_eq!(with("!OURS('')"), None);
}

/// The records of an occurrence, a body and an edge are anchors.
#[test]
fn a_body_and_an_edge_are_anchors() {
    let ex = beside(
        "#900001=REQUIREMENT_ASSIGNMENT('R','','','');
#900002=REQUIREMENT_ASSIGNED_OBJECT(#900001,(@body,@edge,@product,#900004,#900005));
#900003=PRODUCT_DEFINITION('sub','',$,$);
#900004=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u','','',@definition,#900003,$);
#900005=PRODUCT_DEFINITION_SHAPE('','',#900004);",
    );
    let nets = nets(&ex);
    let [net] = all(&nets)[..] else { panic!() };
    assert_eq!(net.records(), [900_001, 900_002]);
    let anchors: Vec<Anchor> = net
        .anchors()
        .iter()
        .map(|a| nets.anchor(*a).unwrap())
        .collect();
    let body = ids(&ex, "MANIFOLD_SOLID_BREP")[0];
    let edge = ids(&ex, "EDGE_CURVE")[0];
    let (definition, usage) = (ids(&ex, "PRODUCT_DEFINITION")[0], 900_004);
    for anchor in [
        Anchor::Body(body),
        Anchor::Edge(edge),
        Anchor::Part {
            definition,
            record: PartRecord::Product,
        },
        Anchor::Occurrence {
            usage,
            record: UseRecord::Usage,
        },
        Anchor::Occurrence {
            usage,
            record: UseRecord::Shape,
        },
    ] {
        assert!(anchors.contains(&anchor), "{anchor:?} in {anchors:?}");
    }
    assert_eq!(anchors.len(), 5);
}

/// A tolerance that the PMI read gives is an anchor, by its part and its place there.
#[test]
fn a_tolerance_is_an_anchor() {
    let plate = include_str!("data/plate_pmi.step");
    let pmi = scx_step::pmi::read(&exchange(plate)).parts.remove(0);
    let tolerance = pmi.ids.tolerances[0].entity;
    let (data, end) = plate.rsplit_once("ENDSEC;").unwrap();
    let ex = exchange(&format!(
        "{data}#900001=REQUIREMENT_ASSIGNMENT('R','','',#{tolerance});\nENDSEC;{end}"
    ));
    let nets = nets(&ex);
    assert_eq!(all(&nets)[0].anchors(), [tolerance]);
    let record = pmi.ids.records()[&tolerance];
    let shape = pmi.shape;
    assert_eq!(
        nets.anchor(tolerance).unwrap(),
        Anchor::Pmi {
            shape,
            record,
            entity: PmiEntity::Own
        }
    );
}

/// A callout shows a requirement's aspect: the callout has the association, and the requirement
/// does not bring the drawing. A name of the drawing goes with it, one of the aspect is by itself.
#[test]
fn a_requirement_does_not_bring_the_drawing() {
    let ex = beside(&format!(
        "{}#900101=DRAUGHTING_MODEL('',(#900102),@context);
#900102=DRAUGHTING_CALLOUT('',(#900103));
#900103=ANNOTATION_OCCURRENCE('',(),#900104);
#900104=GEOMETRIC_CURVE_SET('',());
#900105=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#900012,#900101,#900102);
#900106=ID_ATTRIBUTE('drawing',#900101);
#900107=ID_ATTRIBUTE('aspect',#900012);",
        requirement(90001, "@face"),
    ));
    let nets = nets(&ex);
    assert_eq!(roots(&nets), [900_011, 900_102, 900_107]);
    let [requirement, drawing, name] = all(&nets)[..] else {
        panic!()
    };
    assert_eq!(requirement.records().len(), 4);
    let drawn = drawing.records().iter().filter(|r| **r > 900_100);
    assert!(drawn.eq(&(900_101..=900_106).collect::<Vec<_>>()));
    assert!(drawing.records().contains(&900_012));
    assert_eq!(name.records(), [900_012, 900_013, 900_107]);
}

/// A tolerance the import reads has a measure that a net says more about: the net does not lead to
/// the tolerance, and [`Nets::named`] does.
#[test]
fn an_anchor_that_names_a_net_is_told() {
    let plate = include_str!("data/plate_pmi.step");
    let ex = exchange(plate);
    let pmi = scx_step::pmi::read(&ex).parts.remove(0);
    let tolerance = pmi.ids.tolerances[0].entity;
    let e = ex.get(tolerance).unwrap();
    let magnitude = e.records().iter().find(|r| r.params.len() > 2).unwrap();
    let magnitude = magnitude.params[2].as_ref_id().unwrap();
    let (data, end) = plate.rsplit_once("ENDSEC;").unwrap();
    let ex = exchange(&format!(
        "{data}#900001=MEASURE_QUALIFICATION('','',#{magnitude},(#900002));
#900002=VALUE_FORMAT_TYPE_QUALIFIER('NR2 1.2');\nENDSEC;{end}"
    ));
    let nets = nets(&ex);
    let [net] = all(&nets)[..] else { panic!() };
    assert_eq!((net.root(), net.anchors()), (magnitude, &[][..]));
    assert!(nets.named_by(magnitude).contains(&tolerance));
    assert!(matches!(
        nets.anchor(tolerance).unwrap(),
        Anchor::Pmi { .. }
    ));
}

/// Records in several DATA sections are one id space, of which the first section counts.
#[test]
fn several_sections_are_read_as_one() {
    let text = write(&beside(&requirement(90001, "@face"))).unwrap();
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let ex = exchange(&format!(
        "{data}ENDSEC;
DATA;
#900010=REQUIREMENT_ASSIGNMENT('second','','','');
#900020=REQUIREMENT_ASSIGNMENT('R2','','','');
ENDSEC;{end}"
    ));
    assert_eq!(ex.sections.len(), 2);
    let nets = nets(&ex);
    assert_eq!(roots(&nets), [900_011, 900_020]);
    let name = nets.low_level().get(900_010).unwrap().params()[0].as_str();
    assert_eq!(name, Some("R90001"));
}

/// Records that refer to one another at random, with links among them: every net is whole and none
/// is within another, whatever the references do.
#[test]
fn nets_of_random_references_are_whole() {
    let mut seed = 561_u64;
    let mut next = |below: u64| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (seed >> 33) % below
    };
    let block = block();
    let (data, end) = block.rsplit_once("ENDSEC;").unwrap();
    let face = ids(&exchange(&block), "ADVANCED_FACE")[0];
    let mut most = 0;
    for _ in 0..150 {
        let count = 2 + next(40);
        let mut records = String::new();
        for i in 0..count {
            // Now and then a face, or a record that is not there.
            let mut to = || match next(12) {
                0 => face,
                1 => 900_999,
                _ => 900_000 + next(count),
            };
            let (a, b) = (to(), to());
            let record = match next(7) {
                0 => format!("REQUIREMENT_ASSIGNMENT('','',#{a},$)"),
                1 => "PERSON('',$,$,$,$,$)".to_owned(),
                2 => format!("SHAPE_ASPECT('',#{a},#{b},.T.)"),
                3 => format!("GROUP_RELATIONSHIP('','',#{a},#{b})"),
                4 => format!("REQUIREMENT_ASSIGNED_OBJECT(#{a},(#{b}))"),
                5 => format!("ROLE_ASSOCIATION(#{a},#{b})"),
                _ => format!("ID_ATTRIBUTE('',#{a})"),
            };
            records += &format!("#{}={record};\n", 900_000 + i);
        }
        let ex = exchange(&format!("{data}{records}ENDSEC;{end}"));
        most = most.max(nets(&ex).len());
    }
    assert!(most > 5, "{most}");
}

/// NIST's `nist_ctc_01` (US Government work, fetched by `cargo xtask corpus fetch nist-pmi`, never
/// committed): its one saved view with the whole drawing is one net. The curve set beside the solid,
/// which holds one point, is read as free curves and so is in no net. Without `SCX_CORPUS_CACHE` (or
/// the file) the test says so and passes.
#[test]
fn nist_ctc_01_is_a_drawing_and_a_curve() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI file is not read");
        return;
    };
    let file = dir.join("nist-pmi/NIST-PMI-STEP-Files/nist_ctc_01_asme1_ap242-e1.stp");
    let Ok(bytes) = std::fs::read(&file) else {
        eprintln!("no {}: not read", file.display());
        return;
    };
    let ex = exchange(&String::from_utf8_lossy(&bytes));
    let nets = nets(&ex);
    let what: Vec<_> = nets.iter().map(|n| words(n).join(", ")).collect();
    assert_eq!(what, ["drawn annotations, saved views"]);
    let sets = ids(&ex, "GEOMETRIC_CURVE_SET");
    assert_eq!(sets, [634]);
    let curves = read(&ex, &ReadOptions::default()).unwrap().products.curves;
    assert_eq!(curves.iter().map(|c| c.entity).collect::<Vec<_>>(), sets);
    assert!(nets.low_level().get(634).is_none());
    let kinds = |net: &Net, kind: &str| {
        let records = net
            .records()
            .iter()
            .map(|r| nets.low_level().get(*r).unwrap());
        records.filter(|e| e.has(kind)).count()
    };
    assert_eq!(kinds(all(&nets)[0], "DRAUGHTING_CALLOUT"), 23);
    assert_eq!(kinds(all(&nets)[0], "CAMERA_MODEL_D3"), 1);
}

/// A body that no part has is a net, which ends at the faces it shares with one that is read.
#[test]
fn a_body_of_no_product_is_a_net() {
    let ex = exchange(&block());
    let shell = ids(&ex, "CLOSED_SHELL")[0];
    let ex = beside(&format!("#900001=MANIFOLD_SOLID_BREP('second',#{shell});"));
    let nets = nets(&ex);
    let [net] = all(&nets)[..] else { panic!() };
    assert_eq!(words(net), ["bodies"]);
    assert_eq!(net.records(), [shell, 900_001]);
    let faces = ids(&ex, "ADVANCED_FACE").into_iter().map(Anchor::Face);
    assert_eq!(items(&nets, net), faces.collect::<Vec<_>>());
}

/// Two occurrences of one part with a requirement each: each net ends at its own occurrence and
/// not at the part both are of.
#[test]
fn two_occurrences_of_one_part_are_told_apart() {
    let ex = beside(
        "#900001=PRODUCT_DEFINITION('sub','',$,$);
#900002=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u1','','',@definition,#900001,$);
#900003=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u2','','',@definition,#900001,$);
#900004=PRODUCT_DEFINITION_SHAPE('','',#900003);
#900011=REQUIREMENT_ASSIGNMENT('R1','','','');
#900012=REQUIREMENT_ASSIGNED_OBJECT(#900011,(#900002));
#900021=REQUIREMENT_ASSIGNMENT('R2','','','');
#900022=REQUIREMENT_ASSIGNED_OBJECT(#900021,(#900004));",
    );
    let nets = nets(&ex);
    let ends = |net: &Net| -> Vec<Anchor> {
        let ends = net.anchors().iter();
        ends.map(|a| nets.anchor(*a).unwrap()).collect()
    };
    let at = |usage, record| vec![Anchor::Occurrence { usage, record }];
    let found: Vec<_> = nets.iter().map(ends).collect();
    let truth = [at(900_002, UseRecord::Usage), at(900_003, UseRecord::Shape)];
    assert_eq!(found, truth);
}

/// A shape written as a complex record is taken by no reader of the products: it is in the net,
/// which goes on to the usage it is of. The two occurrences are told apart as well.
#[test]
fn a_complex_shape_of_an_occurrence_is_in_the_net() {
    let ex = beside(
        "#900001=PRODUCT_DEFINITION('design','',$,$);
#900002=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u1','','',@definition,#900001,$);
#900003=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u2','','',@definition,#900001,$);
#900004=(PRODUCT_DEFINITION_SHAPE()PROPERTY_DEFINITION('','',#900003));
#900011=REQUIREMENT_ASSIGNMENT('R1','','','');
#900012=REQUIREMENT_ASSIGNED_OBJECT(#900011,(#900002));
#900021=REQUIREMENT_ASSIGNMENT('R2','','','');
#900022=REQUIREMENT_ASSIGNED_OBJECT(#900021,(#900004));",
    );
    let nets = nets(&ex);
    let [first, second] = all(&nets)[..] else {
        panic!()
    };
    assert_eq!(first.records(), [900_011, 900_012]);
    assert_eq!(second.records(), [900_004, 900_021, 900_022]);
    for (net, usage) in [(first, 900_002), (second, 900_003)] {
        assert_eq!(net.anchors(), [usage]);
        let record = UseRecord::Usage;
        let at = Anchor::Occurrence { usage, record };
        assert_eq!(nets.anchor(usage), Some(at));
    }
}

/// Two requirements on `#900103`, which the representation `#900101` lists.
fn two_on_a_listed_item() -> String {
    let one = |n: u64| requirement(n, "#900103").replace("@rep", "#900101");
    let plane = "#900103=PLANE('',#900104);
#900104=AXIS2_PLACEMENT_3D('',#900105,$,$);
#900105=CARTESIAN_POINT('',(1.,2.,3.));
";
    format!("{}{}{plane}", one(90001), one(90002))
}

/// Construction geometry that is read is an anchor by its id, with the representation that lists
/// it. Two requirements on it end there, and no net has a copy of it.
#[test]
fn an_item_of_construction_geometry_is_an_anchor() {
    let ex = beside(&format!(
        "{}#900101=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#900103),@context);
#900102=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',@rep,#900101);",
        two_on_a_listed_item()
    ));
    let known = read(&ex, &ReadOptions::default()).unwrap().products;
    let [item] = &known.construction[..] else {
        panic!()
    };
    assert_eq!((item.entity, item.representation), (900_103, 900_101));
    let nets = nets(&ex);
    let [first, second] = all(&nets)[..] else {
        panic!()
    };
    assert_eq!(first.records(), [900_010, 900_011, 900_012, 900_013]);
    assert_eq!(second.records(), [900_020, 900_021, 900_022, 900_023]);
    for id in [900_101, 900_103] {
        assert_eq!(nets.anchor(id), Some(Anchor::Construction(id)));
        assert!(first.anchors().contains(&id) && second.anchors().contains(&id));
    }
    assert!((900_101..=900_105).all(|id| nets.low_level().get(id).is_none()));
}

/// The same item in a representation of the part's shape is a free surface, which is not read: it
/// is a record of both nets, and of that of the relationship that gives the part the
/// representation, held once ([`consistent`]). It is no anchor.
#[test]
fn an_item_that_is_not_read_is_in_the_nets_on_it() {
    let ex = beside(&format!(
        "{}#900101=GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION('',(#900103),@context);
#900102=SHAPE_REPRESENTATION_RELATIONSHIP('','',@rep,#900101);",
        two_on_a_listed_item()
    ));
    let nets = nets(&ex);
    let [first, second, third] = all(&nets)[..] else {
        panic!("{:?}", roots(&nets))
    };
    assert_eq!(third.root(), 900_102);
    for net in [first, second, third] {
        assert!((900_103..=900_105).all(|id| net.records().contains(&id)));
    }
    assert_eq!(nets.anchor(900_103), None);
    assert!(nets.low_level().get(900_103).is_some());
}

/// A set of curves that is read and the curves and points in it are anchors by their ids. One with
/// a surface in it is not read whole: it is in a net, with the curve.
#[test]
fn free_curves_that_are_read_are_anchors() {
    let file = |set: &str| {
        let on = |n: u64, item: &str| requirement(n, item).replace("@rep", "#900101");
        beside(&format!(
            "{}{}#900101=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#900103),@context);
#900102=SHAPE_REPRESENTATION_RELATIONSHIP('','',@rep,#900101);
#900103={set};
#900104=CIRCLE('',#900105,5.);
#900105=AXIS2_PLACEMENT_3D('',#900106,$,$);
#900106=CARTESIAN_POINT('',(1.,2.,3.));
#900107=PLANE('',#900105);",
            on(90001, "#900103"),
            on(90002, "#900104"),
        ))
    };
    let ex = file("GEOMETRIC_CURVE_SET('',(#900104,#900106))");
    let of_file = nets(&ex);
    let [first, second] = all(&of_file)[..] else {
        panic!()
    };
    for (net, id) in [(first, 900_103), (second, 900_104)] {
        assert!(net.anchors().contains(&id));
        assert_eq!(of_file.anchor(id), Some(Anchor::Curves(id)));
    }
    assert!((900_101..=900_107).all(|id| of_file.low_level().get(id).is_none()));

    let of_file = nets(&file("GEOMETRIC_SET('',(#900104,#900106,#900107))"));
    assert_eq!(of_file.anchor(900_103), None);
    assert!(of_file.low_level().get(900_103).is_some());
    assert!(of_file.low_level().get(900_104).is_some());
}

/// 1,000 sets of 1,000 points come to the bound of an import, and the names count too: with one of
/// 255 letters in each set the last set is given, with 256 none of its points. A net on a point of
/// it ends there in the first case, and has the record in the second: the point is on one side.
#[test]
fn a_point_that_an_import_does_not_reach_is_in_the_net() {
    let file = |letters: usize| {
        let mut records = requirement(90001, "#930999").replace("@rep", "#900101");
        let sets: Vec<String> = (0..1000).map(|i| format!("#{}", 920_000 + i)).collect();
        let shared: String = (0..999).map(|i| format!("#{},", 910_000 + i)).collect();
        records += &format!(
            "#900101=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',({}),@context);
#900102=SHAPE_REPRESENTATION_RELATIONSHIP('','',@rep,#900101);\n",
            sets.join(",")
        );
        for i in 0..999 {
            records += &format!("#{}=CARTESIAN_POINT('',({i}.,0.,0.));\n", 910_000 + i);
        }
        let name = "n".repeat(letters);
        for i in 0..1000 {
            let (set, point) = (920_000 + i, 930_000 + i);
            records += &format!("#{set}=GEOMETRIC_CURVE_SET('',({shared}#{point}));\n");
            records += &format!("#{point}=CARTESIAN_POINT('{name}',({i}.,1.,0.));\n");
        }
        beside(&records)
    };
    for (letters, given) in [(255, true), (256, false)] {
        let ex = file(letters);
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let import = scx_step::import(&ex, &ReadOptions::default(), &mut cx).unwrap();
        let points = import.curves.iter().flat_map(|s| &s.points);
        let made = points.filter(|p| p.entity == 930_999).count();
        assert_eq!(made, usize::from(given), "{letters}");
        let nets = nets::read(&ex, &ReadOptions::default(), &Limits::default()).unwrap();
        let net = nets
            .iter()
            .find(|n| n.records().contains(&900_013))
            .unwrap();
        assert_eq!(net.anchors().contains(&930_999), given, "{letters}");
        assert_eq!(net.records().contains(&930_999), !given, "{letters}");
        assert_eq!(nets.low_level().get(930_999).is_some(), !given, "{letters}");
        let anchor = given.then_some(Anchor::Curves(930_999));
        assert_eq!(nets.anchor(930_999), anchor, "{letters}");
    }
}

/// A list that ends in what is no reference counts each time it is named: 5,000 times 1,000 is
/// over the bound, which the import says.
#[test]
fn a_malformed_list_that_is_named_often_counts() {
    let edges = "@edge,".repeat(999);
    let ex = beside(&format!(
        "#900001=EDGE_BASED_WIREFRAME_MODEL('',({}#900002));
#900002=CONNECTED_EDGE_SET('',({edges}$));
#900003=EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION('',(#900001),@context);
#900004=SHAPE_REPRESENTATION_RELATIONSHIP('','',@rep,#900003);",
        "#900002,".repeat(4999)
    ));
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let import = scx_step::import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let warnings = &import.read.report.warnings;
    let full = |w: &&ImportWarning| matches!(w, ImportWarning::CurvesLeftOut { .. });
    assert_eq!(warnings.iter().filter(full).count(), 1, "{warnings:?}");
    nets_of(&ex);
}

/// What relates two faces is one net that ends at both.
#[test]
fn a_relation_of_two_faces_ends_at_both() {
    let ex = beside(
        "#900001=SHAPE_ASPECT('a','',@shape,.T.);
#900002=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#900001,@rep,@face);
#900003=SHAPE_ASPECT('b','',@shape,.T.);
#900004=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#900003,@rep,@other);
#900005=SHAPE_ASPECT_RELATIONSHIP('gap','',#900001,#900003);
#900006=REQUIREMENT_ASSIGNMENT('R','0.1 apart','','');
#900007=REQUIREMENT_ASSIGNED_OBJECT(#900006,(#900005));",
    );
    let nets = nets(&ex);
    let [net] = all(&nets)[..] else { panic!() };
    assert_eq!(net.records(), (900_001..=900_007).collect::<Vec<_>>());
    let faces = &ids(&ex, "ADVANCED_FACE")[..2];
    assert_eq!(
        items(&nets, net),
        [Anchor::Face(faces[0]), Anchor::Face(faces[1])]
    );
}

/// A file that ends early, and one with ANCHOR and REFERENCE sections, are marked: a record a net
/// is missing can have an explanation.
#[test]
fn an_incomplete_file_is_marked() {
    let whole = write(&beside(
        "#900001=REQUIREMENT_ASSIGNMENT('R','','',#900002);",
    ))
    .unwrap();
    let cut = whole.rsplit_once("ENDSEC;").unwrap().0;
    let options = scx_p21::ParseOptions::default().taking_cut_off();
    let ex = scx_p21::parse_as(cut, &options, &scx_p21::Unwatched)
        .unwrap()
        .exchange;
    let nets = nets(&ex);
    assert!(nets.source().ends_early && !nets.source().reference_section);
    assert_eq!(all(&nets)[0].missing(), [900_002]);
    assert!(nets.to_string().contains("ends early"));
    let sections = "ANCHOR;\n<a>=#900001;\nENDSEC;\nREFERENCE;\n#900002=<b.stp#x>;\nENDSEC;\nDATA;";
    let ex = exchange(&whole.replacen("DATA;", sections, 1));
    let nets = nets_of(&ex);
    let source = nets.source();
    assert!(source.anchor_section && source.reference_section && !source.ends_early);
    assert_eq!(all(&nets)[0].missing(), [900_002]);
    // The sections name records that are not all here, and stay with the file.
    assert_eq!(
        (nets.low_level().anchor.as_ref(), nets.records()),
        (None, 1)
    );
}

/// Hostile files: a chain of 200,000, a record that each of 200,000 names, and a name of 2,000,000
/// letters that 20,000 records name. They end, keep to the limits and count every record.
#[test]
fn hostile_files_end_within_the_limits() {
    let of = |records: &str, limits: Limits, reported: usize| {
        let nets = nets::read(&beside(records), &ReadOptions::default(), &limits).unwrap();
        assert_eq!(nets.reported(), reported);
        assert!(nets.bytes() <= limits.bytes && nets.records() <= limits.records);
        (nets.len(), nets.left_out().len())
    };
    let limits = Limits::default();
    let count = 200_000;
    let chain: String = (0..count)
        .map(|i| format!("#{}=ODD('',#{});\n", 1_000_000 + i, 1_000_001 + i))
        .collect();
    assert_eq!(of(&chain, limits, count), (1, 0));
    let few = Limits {
        records: count - 1,
        ..limits
    };
    assert_eq!(of(&chain, few, count), (0, 1));
    let star = |shared: &str, count: usize| -> String {
        let one = |i| format!("#{}=ODD('',#900001);\n", 1_000_000 + i);
        format!("#900001={shared};\n") + &(0..count).map(one).collect::<String>()
    };
    let (given, left) = of(&star("ODD('')", count), limits, count + 1);
    assert_eq!((given, given + left), (100_000, count));
    let long = format!("ODD_{}('')", "X".repeat(2_000_000));
    assert_eq!(of(&star(&long, 20_000), limits, 20_001), (20_000, 0));
    let small = Limits {
        bytes: 1_000_000,
        ..limits
    };
    assert_eq!(of(&star(&long, 20_000), small, 20_001), (0, 20_000));
}

/// Two requirements with one approval, on a face and on an edge, and one that a layer names, with
/// infinite values, in a file whose header has records with the names that saved nets use.
fn to_save() -> Exchange {
    let mut ex = beside(&format!(
        "{}{}#900031=APPROVAL(#900032,'it''s \\X2\\00E4\\X0\\');
#900032=APPROVAL_STATUS('approved');
#900033=APPLIED_APPROVAL_ASSIGNMENT(#900031,(#900010,#900020));
#900034=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(-1.E999),$);
#900035=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.),*)
  REPRESENTATION_ITEM((1.,1.E999,.T.,\"0A1\",5)));
#900036=REQUIREMENT_ASSIGNMENT('','','',(#900034,#900035,#77777777));
#900037=PRESENTATION_LAYER_ASSIGNMENT('','',(#900036,@face));",
        requirement(90001, "@face"),
        requirement(90002, "@edge"),
    ));
    let own = "HEADER;NET(#1,1.E999);SOURCE();FILE_SCHEMA(('A'));ENDSEC;";
    let text = format!("ISO-10303-21;{own}DATA;ENDSEC;END-ISO-10303-21;");
    ex.header.records.extend(exchange(&text).header.records);
    ex
}

/// Saved nets are the same when they are read again, with the file they are of and all infinite
/// values, and are no STEP file.
#[test]
fn saved_nets_are_read_as_they_were() {
    let ex = to_save();
    let nets = nets_of(&ex);
    assert_eq!(nets.len(), 2);
    assert!(!all(&nets)[1].missing().is_empty());
    let text = nets.to_text().unwrap();
    assert!(parse(&text).is_err());
    let read = load(&text).unwrap();
    assert_eq!(read, nets);
    assert_eq!(read.to_text().unwrap(), text);
    assert_eq!(load(&text.replace('\n', "\r\n")).unwrap(), nets);
    assert_eq!(text.matches("\nINFINITE").count(), 3);
    let reals = format!("{:?}", read.low_level());
    assert!(reals.contains("Real(inf)") && reals.contains("Real(-inf)"));
    // A person who looks at the text finds the records as the file has them.
    assert!(text.contains("#900032=APPROVAL_STATUS('approved');"));

    // The file is known again, and another is not taken for it.
    assert_eq!(read.file(), FileId::of(&ex));
    assert_eq!(read.file().entities, ex.len());
    let was = write(&beside(&requirement(90001, "@face"))).unwrap();
    let id = |text: &str| FileId::of(&exchange(text));
    assert_eq!(id(&was), id(&was.replace(";\n", ";\n\n/* a comment */")));
    for (a, b) in [
        ("'R90001'", "'R90002'"),
        ("#900013=", "#900014="),
        ("'part'", "'Part'"),
    ] {
        assert!(was.contains(a), "{a}");
        assert_ne!(id(&was), id(&was.replacen(a, b, 1)), "{a}");
    }

    // None at all.
    let none = nets_of(&exchange(&block()));
    assert!(none.is_empty());
    assert_eq!(again(&none), none);
}

/// A saved text that is not whole, or not one that this crate wrote, gives its cause.
#[test]
fn a_damaged_text_is_refused() {
    let nets = nets_of(&to_save());
    let text = nets.to_text().unwrap();
    let cause = |text: &str| load(&sealed(text)).unwrap_err();
    let without = |line: &str| {
        let at = text.find(line).unwrap();
        let end = at + text[at..].find(";\n").unwrap() + 2;
        format!("{}{}", &text[..at], &text[end..])
    };
    let unsealed = |text: &str| load(text).unwrap_err();
    assert_eq!(unsealed(""), LoadError::NotNets);
    assert_eq!(unsealed(&block()), LoadError::NotNets);
    // A later version is told from damage, whatever follows.
    let later = unsealed("SCX-STEP-NETS 2 some new way\nof saying it");
    assert_eq!(later, LoadError::Version { found: 2 });
    assert_eq!(later.name(), "saved_nets_version");
    assert_eq!(sealed(&text), text);
    let another = text.replacen("'flat", "'flap", 1);
    assert_ne!(another, text);
    assert_eq!(unsealed(&another), LoadError::Changed);
    let gone = cause(&text.replacen("SOURCE(.F.", "OURS(.F.", 1));
    assert!(matches!(gone, LoadError::Entry { .. }));
    let said = gone.to_string();
    assert!(
        said.ends_with("of the saved nets is not as it was written"),
        "{said}"
    );
    assert_eq!(cause(&without("FILE(")), LoadError::Entry { at: 0 });
    let twice = |from: &str| {
        let at = text.find(from).unwrap();
        let end = at + text[at..].find(";\n").unwrap() + 2;
        format!("{}{}{}", &text[..end], &text[at..end], &text[end..])
    };
    for from in ["\nFILE(", "\nNET(", "\nANCHOR(", "\nNAMED(", "\nINFINITE("] {
        assert!(
            matches!(cause(&twice(from)), LoadError::Entry { .. }),
            "{from}"
        );
    }
    let changed = |a: &str, b: &str| {
        assert!(text.contains(a), "{a}");
        cause(&text.replacen(a, b, 1))
    };
    for (a, b) in [
        (".PART.", ".PARTS."),
        (".FACE.", ".FACES."),
        (".PLUS.", ".BOTH."),
        (".RECORDS.,#900034,0,", ".RECORDS.,#900034,1,"),
        (".RECORDS.,#900034,0,", ".RECORDS.,#900034,-1,"),
        ("(#900010,#900011", "(#900011,#900010"),
        ("NAMED(", "NAMES("),
    ] {
        assert!(matches!(changed(a, b), LoadError::Entry { .. }), "{a}");
    }
    assert_eq!(
        cause(&without("#900032=")),
        LoadError::Missing { id: 900_032 }
    );
    assert!(matches!(
        cause(&without("\nANCHOR(")),
        LoadError::Missing { .. }
    ));
    assert!(matches!(
        cause(&twice("#900032=")),
        LoadError::Damaged(scx_p21::Warning::DuplicateId { id: 900_032 })
    ));
    let both = text.replacen("\nANCHOR(", "\nANCHOR(#900032,.LIST.);\nANCHOR(", 1);
    assert_eq!(cause(&both), LoadError::Both { id: 900_032 });
    // Sections that this crate does not write: one more, one less, another name, an ANCHOR.
    let end = "END-ISO-10303-21;";
    let (body, _) = text.rsplit_once(end).unwrap();
    let sections = [
        format!("{body}DATA('MORE',());\n#5=ODD('');\nENDSEC;\n{end}\n"),
        format!("{}{end}\n", &body[..body.rfind("DATA(").unwrap()]),
        text.replacen("'LISTS'", "'OTHERS'", 1),
        text.replacen("DATA(", "ANCHOR;\n<a>=#1;\nENDSEC;\nDATA(", 1),
    ];
    for text in sections {
        assert_eq!(cause(&text), LoadError::Sections);
    }
    // A record that leads out of its net: to one of the other net, and to nothing at all.
    let status = "#900031=APPROVAL(#900032,";
    for id in [900_036, 77_777_778] {
        let outside = LoadError::Outside { root: 900_011, id };
        assert_eq!(
            changed(status, &format!("#900031=APPROVAL(#{id},")),
            outside
        );
    }
    let missing = text.replacen("(#77777777)", "(#900032)", 1);
    assert_ne!(missing, text);
    assert_eq!(cause(&missing), LoadError::Both { id: 900_032 });
    let cut = cause(&text[..text.len() / 2]);
    assert!(matches!(cut, LoadError::Text(_)), "{cut:?}");
    assert!(std::error::Error::source(&cut).is_some());
}

/// Texts with random damage: read or refused, and what is read is read again as it is.
#[test]
fn random_damage_is_read_or_refused() {
    let text = nets_of(&to_save()).to_text().unwrap();
    let mut rng = scx_base::hash::Rng::new(561);
    let mut below = |n: usize| (rng.next_u64() % n as u64) as usize;
    let (mut read, mut refused) = (0, 0);
    for _ in 0..4000 {
        let mut bytes = text.clone().into_bytes();
        for _ in 0..1 + below(2) {
            let (at, len) = (below(bytes.len()), below(12));
            let from = below(bytes.len());
            let piece = bytes[from..(from + below(12)).min(bytes.len())].to_vec();
            let end = (at + len).min(bytes.len());
            bytes.splice(at..end, piece);
        }
        // As it is, any change is found; with the right check value the entries tell.
        let damaged = String::from_utf8(bytes).unwrap();
        if damaged.lines().ne(text.lines()) {
            assert!(load(&damaged).is_err());
        }
        match load(&sealed(&damaged)) {
            Ok(nets) => {
                assert_eq!(again(&nets), nets);
                read += 1;
            }
            Err(e) => {
                assert!(!e.to_string().is_empty() && !e.name().is_empty());
                refused += 1;
            }
        }
    }
    assert!(read > 100 && refused > 1000, "{read} {refused}");
}

/// A stored text of version 1 reads as it did, and is written again as it is. It has every kind of
/// anchor and of entry.
#[test]
fn a_stored_text_of_version_1_reads() {
    let text = include_str!("data/nets_v1.txt");
    let nets = load(text).unwrap();
    assert_eq!(nets.to_text().unwrap(), text);
    let source = nets.source();
    assert!(source.ends_early && source.anchor_section && source.reference_section);
    assert_eq!((nets.len(), nets.records(), nets.reported()), (1, 2, 3));
    assert_eq!(
        (nets.file().entities, nets.file().digest),
        (40, 0x00AB_CDEF)
    );
    let [out] = nets.left_out() else { panic!() };
    assert_eq!((out.root, out.over), (70, Limit::Bytes));
    let net = all(&nets)[0];
    assert_eq!((net.root(), net.missing()), (50, &[99][..]));
    assert_eq!(net.edition(), Some(Ap242Edition::First));
    assert_eq!(nets.named_by(51), [21]);
    let part = |record| Anchor::Part {
        definition: 3,
        record,
    };
    let usage = |record| Anchor::Occurrence { usage: 6, record };
    let pmi = |record, entity| Anchor::Pmi {
        shape: 4,
        record,
        entity,
    };
    let own = PmiEntity::Own;
    let anchors = [
        part(PartRecord::Product),
        part(PartRecord::Version),
        part(PartRecord::Definition),
        part(PartRecord::Shape),
        part(PartRecord::Representation),
        usage(UseRecord::Usage),
        usage(UseRecord::Shape),
        usage(UseRecord::Placement),
        Anchor::Body(9),
        Anchor::Mesh(10),
        Anchor::Face(11),
        Anchor::Edge(12),
        Anchor::Vertex(13),
        Anchor::Construction(14),
        Anchor::Curves(15),
        pmi(Record::Datum(0), own),
        pmi(Record::Datum(0), PmiEntity::Datum),
        pmi(Record::Dimension(1), own),
        pmi(Record::Tolerance(2), PmiEntity::Lower(1)),
        pmi(Record::Target(3), own),
        Anchor::List,
        pmi(Record::Note(4), own),
        pmi(Record::General(5), own),
        pmi(Record::Overall(6), own),
        pmi(Record::Unspecified(7), own),
        Anchor::File(26),
    ];
    let all: Vec<_> = nets.anchors().collect();
    assert_eq!(all, (1..).zip(anchors).collect::<Vec<_>>());
}

/// Texts made to take long or much: over the limits, deep, with a record that a million entries
/// name, and with as many nets. They end, refused or read.
#[test]
fn large_hostile_texts_end() {
    let small = Nets::text_limits().with_memory(1 << 20);
    let text = nets_of(&to_save()).to_text().unwrap();
    assert!(Nets::from_text(&text, small).is_ok());
    let long = text.replacen("'flat", &format!("'{}", "x".repeat(1 << 20)), 1);
    let over = Nets::from_text(&sealed(&long), small).unwrap_err();
    assert!(matches!(over, LoadError::Text(_)), "{over:?}");
    let mut bytes = Nets::text_limits();
    bytes.bytes = 1000;
    let over = Nets::from_text(&text, bytes).unwrap_err();
    assert!(matches!(over, LoadError::Text(_)), "{over:?}");

    let made = |head: &str, data: &str| {
        sealed(&format!(
            "\nISO-10303-21;\nHEADER;\nFILE(1,\"00000000000000000\");\n{head}\
SOURCE(.F.,.F.,.F.,0);\nENDSEC;\nDATA('RECORDS',());\n{data}ENDSEC;\n\
DATA('LISTS',());\nENDSEC;\nEND-ISO-10303-21;\n"
        ))
    };
    assert!(load(&made("", "")).unwrap().is_empty());
    let deep = format!("#1=ODD({}{});\n", "(".repeat(100_000), ")".repeat(100_000));
    let deep = load(&made("", &deep)).unwrap_err();
    assert!(matches!(deep, LoadError::Text(_)), "{deep:?}");
    let count = 200_000;
    let each = |of: &dyn Fn(usize) -> String| (1..=count).map(of).collect::<String>();
    let nets = each(&|n| match n {
        1 => "NET(#1,(),(#1),(),());\n".to_owned(),
        n => format!("NET(#{n},(),(#1,#{n}),(),());\n"),
    });
    let records = each(&|n| format!("#{n}=ODD(#1);\n"));
    let nets = load(&made(&nets, &records)).unwrap();
    assert_eq!((nets.len(), nets.records()), (count, count));
    let infinite = each(&|n| format!("INFINITE(.RECORDS.,#1,{n},.PLUS.);\n"));
    let zeros = format!("#1=ODD(1.{});\n", ",0.".repeat(count));
    let nets = load(&made(&infinite, &zeros)).unwrap();
    assert_eq!(format!("{nets:?}").matches("Real(inf)").count(), count);
    let ids: Vec<String> = (1..=count).map(|n| format!("#{n}")).collect();
    let named = format!(
        "NET(#1,(),({}),(),());\nNAMED(#1,({}));\n",
        ids.join(","),
        ids.join(",")
    );
    let refused = load(&made(&named, &records)).unwrap_err();
    assert!(matches!(refused, LoadError::Missing { .. }), "{refused:?}");

    // The first line counts too, and is not gone through before its length is known.
    let text = made("", "");
    let mut whole = Nets::text_limits();
    whole.bytes = text.len();
    assert!(Nets::from_text(&text, whole).is_ok());
    let padded = text.replacen('\n', &format!("{}\n", " ".repeat(1000)), 1);
    assert!(load(&padded).is_ok());
    let over = Nets::from_text(&padded, whole).unwrap_err();
    assert!(matches!(over, LoadError::Text(_)), "{over:?}");

    // Many nets that share one long list: of the same record over and over, which counts once, and
    // of many. What they would take together is held to the limits.
    let sharing = |nets: usize, many: usize, list: &str| {
        let shared: Vec<String> = (1..=many).map(|n| format!("#{n}")).collect();
        let shared = shared.join(",");
        let ids = || 1_000_000..1_000_000 + nets;
        let roots: String = ids()
            .map(|n| format!("NET(#{n},(),({shared},#{n}),(),());\n"))
            .collect();
        let records: String = (1..=many)
            .map(|n| format!("#{n}=ODD(({list}));\n"))
            .chain(ids().map(|n| format!("#{n}=ODD(#1);\n")))
            .collect();
        made(&roots, &records)
    };
    let again = vec!["#1"; count].join(",");
    let nets = load(&sharing(20_000, 1, &again)).unwrap();
    assert_eq!((nets.len(), nets.records()), (20_000, 20_001));
    let each: Vec<String> = (1..=100).map(|n| format!("#{n}")).collect();
    let text = sharing(1000, 100, &each.join(","));
    assert_eq!(load(&text).unwrap().len(), 1000);
    let mut few = Nets::text_limits();
    few.bytes = 1 << 20;
    assert!(text.len() < few.bytes);
    let refused = Nets::from_text(&text, few).unwrap_err();
    assert_eq!(refused, LoadError::Work);
    assert_eq!(refused.name(), "saved_nets_work");
}
