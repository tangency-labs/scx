// Written for solidcorex. Apache-2.0.
//! Part 21 point and direction references in a solid's placement (issue 931).

use std::collections::BTreeMap;

use scx_p21::links::{self, Problem as Link};
use scx_p21::{DataSection, Instance, Param};
use scx_step::external::MAX_EXTERNAL_TEXT;
use scx_step::external::points::{Bound, Delivery, Finding, Problem, Unbound};
use scx_step::write::WriteError;

use super::*;

// #40 uses the other file's point via #91. #100 uses the local #42.
fn model() -> Exchange {
    let records = "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#91,$,$);
#42=CARTESIAN_POINT('',(0.,0.,0.));
#100=BLOCK('here',#101,1.,2.,3.);
#101=AXIS2_PLACEMENT_3D('',#42,$,$);";
    exchange(&part(Unit::Mm, "#40,#100", records).replace(
        "ENDSEC;\nDATA;",
        "ENDSEC;\nREFERENCE;#91=<part.stp#tip>;ENDSEC;\nDATA;",
    ))
}

pub(super) fn member(anchors: &str, data: &str) -> Exchange {
    exchange(&format!(
        "ISO-10303-21;HEADER;ENDSEC;ANCHOR;{anchors}ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;"
    ))
}

fn bind<'d>(delivery: &'d Delivery<'_>) -> Bound<'d> {
    delivery
        .bind_points(&mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

pub(super) fn built(ex: &Exchange) -> Import {
    run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap()
}

// A block's least corner, measured on the imported body.
fn corner(body: &Brep) -> [f64; 3] {
    assert_eq!(body.vertices().len(), 8);
    body.vertices()
        .map(|v| v.point())
        .fold([f64::INFINITY; 3], |[x, y, z], p| {
            [x.min(p.x), y.min(p.y), z.min(p.z)]
        })
}

#[test]
fn the_other_files_point_places_only_its_own_block() {
    let mut root = model();
    root.signatures.push("source only".to_owned());
    for id in [42, 107] {
        let other = member(
            &format!("<tip>=#{id};"),
            &format!(
                "#1=VERTEX_POINT('',#{id});ENDSEC;DATA;#{id}=CARTESIAN_POINT('tool''s tip',(2.,3.,5.));"
            ),
        );
        let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = bind(&delivery);
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        assert!(bound.exchange.signatures.is_empty());
        assert!(bound.exchange.reference.is_none());
        assert_eq!(bound.exchange.get(91), other.get(id));
        assert_eq!(bound.exchange.get(42), root.get(42));
        assert_eq!(
            bound.exchange.get(91).unwrap().params()[0].as_str(),
            Some("tool's tip")
        );
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), 2, "{:?}", got.read.skipped);
        assert_eq!(
            corner(&got.built.iter().find(|b| b.entity == 40).unwrap().body),
            [2., 3., 5.]
        );
        assert_eq!(
            corner(&got.built.iter().find(|b| b.entity == 100).unwrap().body),
            [0.; 3]
        );
    }
    assert!(root.get(91).is_none());
    assert_eq!(root.signatures, ["source only"]);
    assert_eq!(links::references(&root).next().unwrap().id, 91);
}

fn refused(root: &Exchange, other: Option<&Exchange>, want: Finding<'_>) {
    let mut files = BTreeMap::from([("root.stp", root)]);
    if let Some(other) = other {
        files.insert("part.stp", other);
    }
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = bind(&delivery);
    assert_eq!(bound.findings, [want]);
    assert!(bound.exchange.get(91).is_none());
    let got = built(&bound.exchange);
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].entity, 100);
    assert_eq!(corner(&got.built[0].body), [0.; 3]);
    near(measure(&got.built[0].body).volume, 6., 6., "volume");
    assert_eq!(got.read.skipped.len(), 1);
    assert_eq!(got.read.skipped[0].entity, 40);
}

fn at_source(problem: Link<'_>) -> Finding<'_> {
    Finding {
        source: 91,
        document: "root.stp",
        id: 91,
        problem: Problem::Link(problem),
    }
}

#[test]
fn missing_document() {
    refused(&model(), None, at_source(Link::MissingDocument("part.stp")));
}

#[test]
fn missing_anchor() {
    let other = member("<else>=#42;", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    refused(
        &model(),
        Some(&other),
        at_source(Link::MissingAnchor("tip")),
    );
}

#[test]
fn repeated_anchor() {
    let other = member(
        "<tip>=#42;<tip>=#42;",
        "#42=CARTESIAN_POINT('',(2.,3.,5.));",
    );
    refused(
        &model(),
        Some(&other),
        at_source(Link::RepeatedAnchor("tip")),
    );
}

#[test]
fn wrong_type_and_malformed_point_name_the_remote_target() {
    for (record, problem) in [
        ("DIRECTION('',(2.,3.,5.))", Problem::WrongType("DIRECTION")),
        ("CARTESIAN_POINT('',(#42,3.,5.))", Problem::InvalidPoint),
    ] {
        let other = member("<tip>=#77;", &format!("#77={record};"));
        refused(
            &model(),
            Some(&other),
            Finding {
                source: 91,
                document: "part.stp",
                id: 77,
                problem,
            },
        );
    }
}

/// Each #42 sets the x direction of one block. The two blocks turn opposite ways about z.
#[test]
fn local_and_external_directions_of_the_same_number_place_different_blocks() {
    let records = "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#92,#44,#91);
#42=DIRECTION('local',(0.,-1.,0.));
#43=CARTESIAN_POINT('',(0.,0.,0.));
#44=DIRECTION('',(0.,0.,1.));
#100=BLOCK('here',#101,1.,2.,3.);
#101=AXIS2_PLACEMENT_3D('',#43,#44,#42);";
    let mut root = exchange(&part(Unit::Mm, "#40,#100", records).replace(
        "ENDSEC;\nDATA;",
        "ENDSEC;\nREFERENCE;#91=<part.stp#axis>;#92=<part.stp#base>;ENDSEC;\nDATA;",
    ));
    root.signatures.push("source only".to_owned());
    for id in [42, 107] {
        let other = member(
            &format!("<axis>=#{id};<base>=#8;"),
            &format!("#{id}=DIRECTION('other',(0.,2.,0.));#8=CARTESIAN_POINT('',(10.,0.,0.));"),
        );
        let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = delivery
            .bind_points_and_directions(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        assert_eq!(bound.exchange.get(42), root.get(42));
        assert_eq!(bound.exchange.get(91), other.get(id));
        assert_eq!(bound.exchange.get(92), other.get(8));
        assert!(bound.exchange.reference.is_none() && bound.exchange.signatures.is_empty());
        let got = built(&bound.exchange);
        assert!(got.read.skipped.is_empty() && got.unbuilt.is_empty());
        assert_eq!(got.built.len(), 2);
        let least = |id| corner(&got.built.iter().find(|b| b.entity == id).unwrap().body);
        // Away: +y for 1 mm and -x for 2 mm. Here: -y for 1 mm and +x for 2 mm.
        assert_eq!(least(40), [8., 0., 0.]);
        assert_eq!(least(100), [0., -1., 0.]);
    }
    assert!(root.get(91).is_none() && root.get(92).is_none());
    assert_eq!(root.signatures, ["source only"]);
}

#[test]
fn a_bound_direction_cannot_place_a_block_as_its_origin() {
    let root = model();
    let other = member("<tip>=#42;", "#42=DIRECTION('',(2.,3.,5.));");
    let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
    let delivery = Delivery::new("root.stp", files).unwrap();
    // The point-only call rejects the target itself. With both kinds allowed, the
    // direction binds but the placement must still reject it where a point is needed.
    assert_eq!(
        bind(&delivery).findings[0].problem,
        Problem::WrongType("DIRECTION")
    );
    let bound = delivery
        .bind_points_and_directions(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(bound.findings.is_empty());
    assert_eq!(bound.exchange.get(91), other.get(42));
    let got = built(&bound.exchange);
    let [skipped] = got.read.skipped.as_slice() else {
        panic!("{:?}", got.read.skipped)
    };
    assert_eq!(skipped.entity, 40);
    let scx_step::SkipReason::Malformed(e) = &skipped.why else {
        panic!("{:?}", skipped.why)
    };
    assert_eq!((e.name(), e.innermost().id()), ("wrong_type", Some(91)));
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].entity, 100);
    assert_eq!(corner(&got.built[0].body), [0.; 3]);
    near(measure(&got.built[0].body).volume, 6., 6., "volume");
}

#[test]
fn a_bad_direction_is_left_out_before_copying_its_ratios() {
    let root = model();
    for ratios in [
        "0.,-0.,0.",
        "1.,2.,3.,4.",
        "#42,1.",
        "1.,1.E400",
        "LENGTH_MEASURE(1.),0.",
    ] {
        let other = member("<tip>=#77;", &format!("#77=DIRECTION('',({ratios}));"));
        let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = delivery
            .bind_points_and_directions(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(
            bound.findings,
            [Finding {
                source: 91,
                document: "part.stp",
                id: 77,
                problem: Problem::InvalidDirection,
            }],
            "{ratios}"
        );
        assert!(bound.exchange.get(91).is_none());
    }
}

#[test]
fn a_cycle_across_two_files() {
    let mut root = model();
    root.anchor = Some("<back>=#91;".to_owned());
    let mut other = member("<tip>=#91;", "");
    other.reference = Some("#91=<root.stp#back>;".to_owned());
    refused(&root, Some(&other), at_source(Link::Cycle));
}

#[test]
fn a_missing_anchor_leaves_a_second_point_reference_usable() {
    let mut root = model();
    root.reference = Some("#91=<part.stp#lost>;#92=<part.stp#kept>;".to_owned());
    let other = member("<kept>=#42;", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = bind(&delivery);
    assert_eq!(bound.findings, [at_source(Link::MissingAnchor("lost"))]);
    assert!(bound.exchange.get(91).is_none());
    assert_eq!(bound.exchange.get(92), other.get(42));
}

#[test]
fn an_ambiguous_local_name_never_falls_back_to_data() {
    let mut root = model();
    root.sections
        .push(DataSection::new(None, vec![(91, root.get(42).unwrap().clone())]).0);
    refused(&root, None, at_source(Link::RepeatedId));
}

#[test]
fn write_a_solid_in_two_files_and_reopen_both() {
    let block = read(&part(
        Unit::Mm,
        "#40",
        "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#42,$,$);
#42=CARTESIAN_POINT('',(2.,3.,5.));",
    ));
    let body = &block.built[0].body;
    let opts = WriteOptions::default().named("root.stp");
    let written = run(|cx| write_bodies("block", &[Body::new("away", body)], &opts, cx)).unwrap();
    for bad in [
        "",
        "../part.stp",
        "ROOT.STP",
        "root.stp.",
        "p#tip",
        "p>;ENDSEC;",
    ] {
        assert!(matches!(
            written.clone().into_point_files(bad, &Stop::new()),
            Err(WriteError::PointFileName)
        ));
    }
    for name in ["part.stp", "renamed.stp"] {
        let (model, points, provenance) = written
            .clone()
            .into_point_files(name, &Stop::new())
            .unwrap();
        assert_eq!(&provenance, written.provenance());
        let root = exchange(&model.text);
        let other = exchange(&points.text);
        assert_eq!(
            root.header.file_description().unwrap().implementation_level,
            "4;2"
        );
        assert_eq!(
            other
                .header
                .file_description()
                .unwrap()
                .implementation_level,
            "4;1"
        );
        let refs: Vec<_> = links::references(&root).collect();
        assert!(!refs.is_empty());
        assert_eq!(refs, links::references(&model.exchange).collect::<Vec<_>>());
        assert_eq!(refs.len(), other.len());
        assert_eq!(other.header.file_name().unwrap().name, name);
        let files = BTreeMap::from([(name, &other), ("root.stp", &root)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = bind(&delivery);
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        for r in refs {
            assert_eq!(r.document, name);
            assert!(root.get(r.id).is_none());
            assert_eq!(bound.exchange.get(r.id), other.get(r.id));
        }
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
        assert_eq!(corner(&got.built[0].body), [2., 3., 5.]);
        near(measure(&got.built[0].body).volume, 6., 6., "volume");
    }
}

/// The references of `root` followed and its records copied are paid for one by one.
#[test]
fn the_work_is_charged_and_stops() {
    let mut root = model();
    // 2,000 names of one point at the end of 60 links.
    let names: String = (1000..3000)
        .map(|id| format!("#{id}=<part.stp#a0>;"))
        .collect();
    root.reference = Some(names);
    let links = |k: usize| format!("#{}=<#a{}>;", 500 + k, k + 1);
    let mut other = member("", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    let anchors: String = (0..59).map(|k| format!("<a{k}>=#{};", 500 + k)).collect();
    other.anchor = Some(anchors + "<a59>=#42;");
    other.reference = Some((0..59).map(links).collect());
    let used = |root: &Exchange| {
        let files = BTreeMap::from([("root.stp", root), ("part.stp", &other)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let mut budget = Budget::unlimited();
        let bound = delivery.bind_points(&mut budget, &Stop::new()).unwrap();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        assert_eq!(bound.exchange.len(), root.len() + 2000);
        let used = budget.used();
        let bind = |limit| delivery.bind_points(&mut Budget::new(limit), &Stop::new());
        assert!(bind(used).is_ok());
        for limit in [0, 1999, used - 1] {
            assert!(matches!(bind(limit), Err(Unbound::Exhausted(e)) if e.limit == limit));
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            delivery.bind_points(&mut Budget::unlimited(), &stop),
            Err(Unbound::Stopped(_))
        ));
        used
    };
    let small = used(&root);
    // A record of 64,000 numbers costs what it holds.
    let list = Param::List(vec![Param::Real(1.); 64_000]);
    let long = Instance::simple("COORDINATES_LIST", vec![list]);
    root.sections
        .push(DataSection::new(None, vec![(9000, long)]).0);
    assert!(used(&root) >= small + 2000);
}

/// Names are the caller's keys, letter for letter: no other file stands in.
#[test]
fn a_file_of_nearly_the_same_name_is_not_taken() {
    let at = |x: &str| member("<tip>=#1;", &format!("#1=CARTESIAN_POINT('',({x},3.,5.));"));
    let (upper, folder, lower) = (at("7."), at("8."), at("2."));
    let root = model();
    let mut files = BTreeMap::from([
        ("root.stp", &root),
        ("Part.stp", &upper),
        ("./part.stp", &folder),
    ]);
    let delivery = Delivery::new("root.stp", files.clone()).unwrap();
    let missing = at_source(Link::MissingDocument("part.stp"));
    assert_eq!(bind(&delivery).findings, [missing]);
    files.insert("part.stp", &lower);
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = bind(&delivery);
    assert!(bound.findings.is_empty());
    assert_eq!(bound.exchange.get(91), lower.get(1));
    assert!(Delivery::new("other.stp", BTreeMap::new()).is_none());
}

#[test]
fn a_point_past_the_limit_of_names_is_named() {
    let mut root = model();
    root.reference = Some("#91=<part.stp#a>;#92=<part.stp#b>;#93=<part.stp#c>;".to_owned());
    let mut other = member("<a>=#1;<b>=#2;<c>=#3;", "");
    let named = |name: String| {
        let at = Param::List(vec![Param::Real(1.); 3]);
        Instance::simple("CARTESIAN_POINT", vec![Param::Str(name), at])
    };
    let points = vec![
        (1, named("n".repeat(MAX_EXTERNAL_TEXT))),
        (2, named("x".to_owned())),
        (3, named(String::new())),
    ];
    other.sections.push(DataSection::new(None, points).0);
    let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = bind(&delivery);
    let past = Finding {
        source: 92,
        document: "part.stp",
        id: 2,
        problem: Problem::NameLimit,
    };
    assert_eq!(bound.findings, [past]);
    assert!(bound.exchange.get(91).is_some() && bound.exchange.get(93).is_some());
    assert!(bound.exchange.get(92).is_none());
}

/// Written as two files, read, a body added, written as two files again and read again. The first
/// file is in inches, and so are the coordinates of the point it takes from the other.
#[test]
fn a_delivery_read_is_written_and_read_again() {
    let blocks = "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#491,$,$);";
    let mut root = exchange(&part(Unit::Inch, "#40", blocks));
    root.reference = Some("#491=<part.stp#tip>;".to_owned());
    root.anchor = Some("<kept>=#40;".to_owned());
    let other = member("<tip>=#7;", "#7=CARTESIAN_POINT('',(2.,3.,5.));");
    let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = bind(&delivery);
    assert!(bound.findings.is_empty(), "{:?}", bound.findings);
    assert_eq!(bound.exchange.anchor, root.anchor);
    let mut bodies = vec![built(&bound.exchange).built.remove(0).body];

    let near_at = |body: &Brep, want: [f64; 3], size: [f64; 3]| {
        for (got, want) in corner(body).into_iter().zip(want) {
            near(got, want, 200., "corner");
        }
        let volume = size.iter().product();
        near(measure(body).volume, volume, volume, "volume");
    };
    let sizes = [[25.4, 50.8, 76.2], [1., 2., 3.]];
    let corners = [[50.8, 76.2, 127.], [0.; 3]];
    near_at(&bodies[0], corners[0], sizes[0]);
    let added = read(&part(
        Unit::Mm,
        "#40",
        "#40=BLOCK('here',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#42,$,$);
#42=CARTESIAN_POINT('',(0.,0.,0.));",
    ));
    for round in 0..2 {
        let list: Vec<_> = bodies.iter().map(|b| Body::new("block", b)).collect();
        let opts = WriteOptions::default().named("root.stp");
        let written = run(|cx| write_bodies("block", &list, &opts, cx)).unwrap();
        let (model, points, _) = written.into_point_files("p.stp", &Stop::new()).unwrap();
        let (model, points) = (exchange(&model.text), exchange(&points.text));
        assert!(
            model
                .instances()
                .all(|(_, e)| e.name() != "CARTESIAN_POINT")
        );
        let files = BTreeMap::from([("root.stp", &model), ("p.stp", &points)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = bind(&delivery);
        assert!(bound.findings.is_empty());
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), round + 1, "{:?}", got.unbuilt);
        bodies = got.built.into_iter().map(|b| b.body).collect();
        for (body, (at, size)) in bodies.iter().zip(corners.into_iter().zip(sizes)) {
            near_at(body, at, size);
        }
        bodies.extend((round == 0).then(|| added.built[0].body.clone()));
    }
}

#[test]
fn a_split_is_stopped() {
    let block = read(&part(
        Unit::Mm,
        "#40",
        "#40=BLOCK('here',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#42,$,$);
#42=CARTESIAN_POINT('',(0.,0.,0.));",
    ));
    let bodies = [Body::new("here", &block.built[0].body)];
    let opts = WriteOptions::default();
    let written = run(|cx| write_bodies("block", &bodies, &opts, cx)).unwrap();
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        written.into_point_files("p.stp", &stop),
        Err(WriteError::Cancelled)
    ));
}

/// The way of #40's x axis goes through both files: the root names an anchor of the other one, which
/// names an anchor of the root again. Without the other file, or in a circle, only #40 is lost.
#[test]
fn a_direction_through_the_other_file_and_back_or_not_there() {
    let records = "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#43,#44,#91);
#42=DIRECTION('',(0.,-3.,0.));
#43=CARTESIAN_POINT('',(0.,0.,0.));
#44=DIRECTION('',(0.,0.,1.));
#100=BLOCK('here',#101,1.,2.,3.);
#101=AXIS2_PLACEMENT_3D('',#43,$,$);";
    let mut root = exchange(&part(Unit::Mm, "#40,#100", records).replace(
        "ENDSEC;\nDATA;",
        "ENDSEC;\nREFERENCE;#91=<part.stp#axis>;ENDSEC;\nDATA;",
    ));
    let mut other = member("<axis>=#7;", "");
    other.reference = Some("#7=<root.stp#own>;".to_owned());
    for (own, there) in [("#42", true), ("#42", false), ("#91", true)] {
        root.anchor = Some(format!("<own>={own};"));
        let mut files = BTreeMap::from([("root.stp", &root)]);
        if there {
            files.insert("part.stp", &other);
        }
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = delivery
            .bind_points_and_directions(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let got = built(&bound.exchange);
        let least = |id| Some(corner(&got.built.iter().find(|b| b.entity == id)?.body));
        assert_eq!(least(100), Some([0.; 3]));
        if own == "#42" && there {
            assert!(bound.findings.is_empty(), "{:?}", bound.findings);
            assert_eq!(bound.exchange.get(91), root.get(42));
            // x along -y and y along +x.
            assert_eq!(least(40), Some([0., -1., 0.]));
            continue;
        }
        let why = if there {
            Link::Cycle
        } else {
            Link::MissingDocument("part.stp")
        };
        let [finding] = &bound.findings[..] else {
            panic!("{:?}", bound.findings)
        };
        assert_eq!((finding.source, finding.problem), (91, Problem::Link(why)));
        assert_eq!(least(40), None);
        assert_eq!(got.read.skipped[0].entity, 40);
    }
}
