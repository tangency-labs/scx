// Written for solidcorex. Apache-2.0.
//! Placements that another Part 21 file supplies, with the point and the directions they name there
//! (issue 931).

use scx_p21::exchange::Record;
use scx_p21::links::Problem as Link;
use scx_p21::part42::read::Reader;
use scx_p21::{DataSection, Instance, Param, write};
use scx_step::external::MAX_EXTERNAL_TEXT;
use scx_step::external::points::{Bound, Copied, Delivery, Finding, OtherUnits, Problem, Unbound};

use super::points::{built, member};
use super::*;

/// z as in the root and x along its y: the block's x goes to y, and its y to -x.
const TURNED_PLACE: &str = "#42=AXIS2_PLACEMENT_3D('turned',#43,#44,#45);
#43=CARTESIAN_POINT('tip',(2.,3.,5.));
#44=DIRECTION('up',(0.,0.,1.));
#45=DIRECTION('along',(0.,2.,0.));";

/// Where that puts a block of 1 x 2 x 3.
const TURNED_BOX: [[f64; 3]; 2] = [[0., 3., 5.], [2., 4., 8.]];

/// A root with `records` and the `links` of its REFERENCE section, listing `items`.
fn model(unit: Unit, items: &str, links: &str, records: &str) -> Exchange {
    exchange(&part(unit, items, records).replace(
        "ENDSEC;\nDATA;",
        &format!("ENDSEC;\nREFERENCE;{links}ENDSEC;\nDATA;"),
    ))
}

/// The other file places #40, and the root's own #42 places #100. All the numbers of
/// [`TURNED_PLACE`] are something else here.
const TWO_BLOCKS: &str = "#40=BLOCK('away',#91,1.,2.,3.);
#42=AXIS2_PLACEMENT_3D('own',#43,$,$);
#43=CARTESIAN_POINT('',(0.,0.,0.));
#44=DIRECTION('',(0.,0.,-1.));
#45=DIRECTION('',(1.,0.,0.));
#100=BLOCK('here',#42,1.,2.,3.);";

fn root() -> Exchange {
    model(Unit::Mm, "#40,#100", "#91=<part.stp#place>;", TWO_BLOCKS)
}

fn delivery<'a>(root: &'a Exchange, others: &[(&'a str, &'a Exchange)]) -> Delivery<'a> {
    let files = others.iter().copied().chain([("root.stp", root)]);
    Delivery::new("root.stp", files.collect()).unwrap()
}

fn bind<'d>(delivery: &'d Delivery<'_>) -> Bound<'d> {
    delivery
        .bind_placements(&mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// The least and the greatest corner of the block read from #`entity`, if there is one.
fn block(got: &Import, entity: u64) -> Option<[[f64; 3]; 2]> {
    let body = &got.built.iter().find(|b| b.entity == entity)?.body;
    assert_eq!(body.vertices().len(), 8);
    let points = body.vertices().map(|v| v.point());
    let ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    Some(points.fold(ends, |[a, b], p| {
        [
            [a[0].min(p.x), a[1].min(p.y), a[2].min(p.z)],
            [b[0].max(p.x), b[1].max(p.y), b[2].max(p.z)],
        ]
    }))
}

fn at(got: Option<[[f64; 3]; 2]>, want: [[f64; 3]; 2], mm: f64, what: &str) {
    let got = got.unwrap_or_else(|| panic!("{what}: no body"));
    for (got, want) in got.iter().flatten().zip(want.iter().flatten()) {
        near(*got, want * mm, 100. * mm, what);
    }
}

fn reopen(ex: &Exchange) -> Exchange {
    exchange(&write(ex).unwrap())
}

#[test]
fn the_other_files_placement_turns_only_its_own_block() {
    // The same with other numbers, in another order and in two sections.
    let renumbered = "#7=DIRECTION('up',(0.,0.,1.));
#8=AXIS2_PLACEMENT_3D('turned',#100,#7,#40);
ENDSEC;DATA;#100=CARTESIAN_POINT('tip',(2.,3.,5.));#40=DIRECTION('along',(0.,2.,0.));";
    for unit in [Unit::Mm, Unit::Inch] {
        for (anchor, data) in [("<place>=#42;", TURNED_PLACE), ("<place>=#8;", renumbered)] {
            let what = &format!("{unit:?}, {anchor}");
            // An inch has #90 to #92 already.
            let records = TWO_BLOCKS.replace("#91", "#95");
            let root = model(unit, "#40,#100", "#95=<part.stp#place>;", &records);
            let (root, other) = (reopen(&root), reopen(&member(anchor, data)));
            let delivery = delivery(&root, &[("part.stp", &other)]);
            let bound = bind(&delivery);
            assert!(bound.findings.is_empty(), "{what}: {:?}", bound.findings);
            for (id, own) in root.instances() {
                assert_eq!(bound.exchange.get(id), Some(own), "{what}");
            }
            // Above #100. Each is what it says it is.
            let numbers: Vec<_> = bound.copied.iter().map(|c| c.number).collect();
            assert_eq!(numbers, [101, 102, 103], "{what}");
            for c in &bound.copied {
                assert_eq!(c.document, "part.stp");
                assert_eq!(bound.exchange.get(c.number), other.get(c.id), "{what}");
            }
            assert_eq!(bound.exchange.len(), root.len() + 4, "{what}");
            // The copy is a file of its own.
            for ex in [&bound.exchange, &reopen(&bound.exchange)] {
                let got = built(ex);
                assert!(got.read.skipped.is_empty() && got.unbuilt.is_empty());
                at(block(&got, 40), TURNED_BOX, unit.mm(), what);
                at(block(&got, 100), [[0.; 3], [1., 2., 3.]], unit.mm(), what);
                for b in &got.built {
                    let full = run(|cx| check(&b.body, cx, Scope::Full)).unwrap();
                    assert!(full.list.is_empty() && full.undecided.is_empty(), "{what}");
                    comes_back(&b.body, 6, what);
                }
            }
        }
    }
}

/// An `AXIS1_PLACEMENT` places a cylinder of height 20 and radius 5. Without a direction, its axis
/// is z.
#[test]
fn the_other_files_axis_places_a_cylinder() {
    let records = "#40=RIGHT_CIRCULAR_CYLINDER('',#91,20.,5.);
#43=CARTESIAN_POINT('',(0.,0.,0.));";
    let root = model(Unit::Mm, "#40", "#91=<part.stp#axis>;", records);
    for (axis, centre) in [("#44", [12., 3., 5.]), ("$", [2., 3., 15.])] {
        let other = member(
            "<axis>=#42;",
            &format!(
                "#42=AXIS1_PLACEMENT('',#43,{axis});#43=CARTESIAN_POINT('',(2.,3.,5.));
#44=DIRECTION('',(3.,0.,0.));"
            ),
        );
        let delivery = delivery(&root, &[("part.stp", &other)]);
        let bound = bind(&delivery);
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        assert_eq!(bound.copied.len(), if axis == "$" { 1 } else { 2 });
        let got = built(&bound.exchange);
        let mass = measure(&got.built[0].body);
        let volume = 500. * core::f64::consts::PI;
        near(mass.volume, volume, volume, axis);
        let off = mass.centroid().unwrap() - Point3::new(centre[0], centre[1], centre[2]);
        near(off.length(), 0., 100., axis);
        comes_back(&got.built[0].body, 3, axis);
    }
}

/// The other file says where a mapped item goes, and where the origin of the map is.
#[test]
fn the_other_files_placements_place_a_mapped_item() {
    let records = "#40=BLOCK('',#30,1.,2.,3.);
#30=AXIS2_PLACEMENT_3D('',#31,$,$);
#31=CARTESIAN_POINT('',(0.,0.,0.));
#41=SHAPE_REPRESENTATION('',(#40),#14);
#42=REPRESENTATION_MAP(#92,#41);
#43=MAPPED_ITEM('',#42,#91);";
    let links = "#91=<part.stp#place>;#92=<part.stp#origin>;";
    let root = model(Unit::Mm, "#43", links, records);
    let origin = "#50=AXIS2_PLACEMENT_3D('',#51,$,$);#51=CARTESIAN_POINT('',(1.,0.,0.));";
    let other = member(
        "<place>=#42;<origin>=#50;",
        &format!("{TURNED_PLACE}{origin}"),
    );
    let delivery = delivery(&root, &[("part.stp", &other)]);
    let bound = bind(&delivery);
    assert!(bound.findings.is_empty(), "{:?}", bound.findings);
    let got = built(&bound.exchange);
    let [placed] = &got.read.products.placed[..] else {
        panic!("{:?}", got.read.products.placed)
    };
    let to = placed.world.placed().unwrap();
    let goes = |x, y, z| to.apply(Point3::new(x, y, z));
    assert_eq!(goes(1., 0., 0.), Point3::new(2., 3., 5.));
    assert_eq!(goes(2., 2., 3.), Point3::new(0., 4., 8.));
}

/// A placement that several bodies use is copied and paid for once. Another name for it has a
/// record of its own, as the root uses it by that number, but no second point or direction.
#[test]
fn what_several_bodies_ask_for_is_copied_once() {
    let other = member(
        "<place>=#42;<axis>=#46;",
        &format!("{TURNED_PLACE}#46=AXIS1_PLACEMENT('',#43,#44);"),
    );
    // The bodies #200 on, each on one of `places`.
    let bound = |links: &str, places: &[u64]| {
        let ids: Vec<_> = (200..)
            .take(places.len())
            .map(|k| format!("#{k}"))
            .collect();
        let blocks: String = (200..)
            .zip(places)
            .map(|(k, p)| format!("#{k}=BLOCK('',#{p},1.,2.,3.);\n"))
            .collect();
        let own = "#42=AXIS2_PLACEMENT_3D('own',#43,$,$);\n#43=CARTESIAN_POINT('',(0.,0.,0.));\n";
        let root = model(Unit::Mm, &ids.join(","), links, &(own.to_owned() + &blocks));
        let delivery = delivery(&root, &[("part.stp", &other)]);
        let mut budget = Budget::unlimited();
        let bound = delivery.bind_placements(&mut budget, &Stop::new()).unwrap();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), places.len());
        for (k, p) in (200..).zip(places) {
            let want = if *p == 42 {
                [[0.; 3], [1., 2., 3.]]
            } else {
                TURNED_BOX
            };
            at(block(&got, k), want, 1., links);
        }
        let used = budget.used();
        for limit in [0, used - 1] {
            assert!(matches!(
                delivery.bind_placements(&mut Budget::new(limit), &Stop::new()),
                Err(Unbound::Exhausted(e)) if e.limit == limit
            ));
        }
        assert!(
            delivery
                .bind_placements(&mut Budget::new(used), &Stop::new())
                .is_ok()
        );
        (bound.exchange.len() - root.len(), bound.copied.len(), used)
    };
    let one = "#91=<part.stp#place>;";
    let once = bound(one, &[91, 42, 42, 42]);
    assert_eq!((once.0, once.1), (4, 3));
    assert_eq!(bound(one, &[91, 91, 91, 91]), once);
    // Four names to look up and one record, which has four parameters.
    let two = bound(
        "#91=<part.stp#place>;#92=<part.stp#place>;",
        &[91, 92, 91, 92],
    );
    assert_eq!((two.0, two.1), (5, 3));
    assert!(
        (once.2 + 5..=once.2 + 6).contains(&two.2),
        "{two:?} {once:?}"
    );
    // An axis at the same point along the same direction brings neither.
    let axis = bound(
        "#91=<part.stp#place>;#92=<part.stp#axis>;",
        &[91, 42, 42, 42],
    );
    assert_eq!((axis.0, axis.1), (5, 3));
}

/// One finding, which names what failed; nothing of the placement is copied, and #100 stays.
#[test]
fn a_placement_with_a_part_missing_or_wrong_is_left_out_whole() {
    let point = "#43=CARTESIAN_POINT('',(2.,3.,5.));";
    let up = "#44=DIRECTION('',(0.,0.,1.));";
    let along = "#45=DIRECTION('',(0.,1.,0.));";
    let place = "#42=AXIS2_PLACEMENT_3D('',#43,#44,#45);";
    let whole = format!("{place}{point}{up}{along}");
    let missing = Problem::Link(Link::MissingInstance);
    let bad = Problem::InvalidPlacement;
    let cases = [
        (format!("{place}{up}{along}"), 43, missing),
        (format!("{place}{point}{along}"), 44, missing),
        (format!("{place}{point}{up}"), 45, missing),
        (
            whole.replace("#43,#44", "#44,#44"),
            44,
            Problem::WrongType("DIRECTION"),
        ),
        (
            whole.replace("#43,#44", "#43,#43"),
            43,
            Problem::WrongType("CARTESIAN_POINT"),
        ),
        (
            whole.replace("#44,#45", "#44,#42"),
            42,
            Problem::WrongType("AXIS2_PLACEMENT_3D"),
        ),
        (
            whole.replace("(0.,1.,0.)", "(0.,0.,0.)"),
            45,
            Problem::InvalidDirection,
        ),
        (
            whole.replace("(2.,3.,5.)", "(2.,3.,5.,7.)"),
            43,
            Problem::InvalidPoint,
        ),
        (
            whole.replace("(2.,3.,5.)", "(#44)"),
            43,
            Problem::InvalidPoint,
        ),
        (whole.replace("#43,#44", "$,#44"), 42, bad),
        (whole.replace("#43,#44", "#43,*"), 42, bad),
        (whole.replace("#43,#44", "#43,(#44)"), 42, bad),
        (whole.replace("#44,#45", "#44"), 42, bad),
        (whole.replace("#44,#45", "#44,#45,$"), 42, bad),
        (whole.replace("'',#43", "$,#43"), 42, bad),
        (
            whole.replace("AXIS2_PLACEMENT_3D", "AXIS1_PLACEMENT"),
            42,
            bad,
        ),
        (
            whole.replace(place, "#42=AXIS2_PLACEMENT_2D('',#43,#45);"),
            42,
            Problem::WrongType("AXIS2_PLACEMENT_2D"),
        ),
    ];
    let root = root();
    let lost = |other: &Exchange, want: Finding<'_>, what: &str| {
        let delivery = delivery(&root, &[("part.stp", other)]);
        let bound = bind(&delivery);
        assert_eq!(bound.findings, [want], "{what}");
        assert_eq!(
            (bound.exchange.len(), &bound.copied[..]),
            (root.len(), &[][..]),
            "{what}"
        );
        let got = built(&bound.exchange);
        assert_eq!((got.built.len(), block(&got, 40)), (1, None), "{what}");
        assert_eq!(block(&got, 100), Some([[0.; 3], [1., 2., 3.]]), "{what}");
        assert_eq!(got.read.skipped.len(), 1, "{what}");
        assert_eq!(got.read.skipped[0].entity, 40, "{what}");
    };
    let in_part = |id, problem| Finding {
        source: 91,
        document: "part.stp",
        id,
        problem,
    };
    for (data, id, problem) in cases {
        lost(&member("<place>=#42;", &data), in_part(id, problem), &data);
    }
    // A complex instance is not taken apart.
    let mut other = member("<place>=#42;", &format!("{point}{up}{along}"));
    let complex = Instance::complex(vec![
        Record::new("AXIS2_PLACEMENT_3D", vec![Param::Ref(44), Param::Ref(45)]),
        Record::new("PLACEMENT", vec![Param::Ref(43)]),
        Record::new("REPRESENTATION_ITEM", vec![Param::Str(String::new())]),
    ]);
    other
        .sections
        .push(DataSection::new(None, vec![(42, complex)]).0);
    lost(&other, in_part(42, bad), "complex");
    // The point is a REFERENCE that leads nowhere, to itself, or beside a record of its number.
    for (links, anchors, data, why) in [
        (
            "#43=<third.stp#tip>;",
            "",
            "",
            Link::MissingDocument("third.stp"),
        ),
        ("#43=<#lost>;", "", "", Link::MissingAnchor("lost")),
        ("#43=<#loop>;", "<loop>=#43;", "", Link::Cycle),
        ("#43=<#up>;", "<up>=#44;", point, Link::RepeatedId),
    ] {
        let mut other = member(
            &format!("<place>=#42;{anchors}"),
            &format!("{place}{up}{along}{data}"),
        );
        other.reference = Some(links.to_owned());
        lost(&other, in_part(43, Problem::Link(why)), links);
    }
    // So does the placement itself.
    let gone = Problem::Link(Link::MissingAnchor("place"));
    let at_root = Finding {
        document: "root.stp",
        ..in_part(91, gone)
    };
    lost(&member("<other>=#42;", &whole), at_root, "no anchor");
}

/// The placement's point is in a third file and its x direction in the root, which part.stp names in
/// its own REFERENCE section. Where these lead round in a circle there is a finding for each name.
#[test]
fn a_placements_parts_can_be_in_other_files() {
    let mut root = root();
    root.anchor = Some("<z>=#44;<x>=#45;".to_owned());
    let mut other = member(
        "<place>=#42;<round>=#43;",
        "#42=AXIS2_PLACEMENT_3D('',#43,#44,#45);#44=DIRECTION('',(0.,1.,0.));",
    );
    other.reference = Some("#43=<third.stp#tip>;#45=<root.stp#x>;".to_owned());
    let mut third = member("<tip>=#42;", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    {
        let delivery = delivery(&root, &[("part.stp", &other), ("third.stp", &third)]);
        let bound = bind(&delivery);
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        let copied = [
            ("third.stp", 42, 101),
            ("part.stp", 44, 102),
            ("root.stp", 45, 103),
        ];
        let copied = copied.map(|(document, id, number)| Copied {
            number,
            document,
            id,
        });
        assert_eq!(bound.copied, copied);
        // z along y, x along x, and so y along -z.
        let want = [[2., 3., 3.], [3., 6., 5.]];
        at(block(&built(&bound.exchange), 40), want, 1., "three files");
    }
    third.anchor = Some("<tip>=#9;".to_owned());
    third.sections = Vec::new().into();
    third.reference = Some("#9=<part.stp#round>;".to_owned());
    root.reference = Some("#91=<part.stp#place>;#92=<third.stp#tip>;".to_owned());
    let delivery = delivery(&root, &[("part.stp", &other), ("third.stp", &third)]);
    let bound = bind(&delivery);
    let finding = |source, document, id| Finding {
        source,
        document,
        id,
        problem: Problem::Link(Link::Cycle),
    };
    let want = [finding(91, "part.stp", 43), finding(92, "third.stp", 9)];
    assert_eq!(bound.findings, want);
    let got = built(&bound.exchange);
    assert_eq!((got.built.len(), block(&got, 40)), (1, None));
}

/// A number that the root names and nothing defines is not given to what is copied: the point of
/// #42 is missing, and must not become the point of the other file.
#[test]
fn what_is_missing_in_the_root_stays_missing() {
    let other = member("<place>=#42;", TURNED_PLACE);
    let records = TWO_BLOCKS.replace("('own',#43", "('own',#101");
    let mut root = model(Unit::Mm, "#40,#100", "#91=<part.stp#place>;", &records);
    let first = |root: &Exchange| {
        let delivery = delivery(root, &[("part.stp", &other)]);
        let bound = bind(&delivery);
        assert!(bound.exchange.get(101).is_none());
        let got = built(&bound.exchange);
        at(block(&got, 40), TURNED_BOX, 1., "away");
        assert_eq!((got.built.len(), got.read.skipped[0].entity), (1, 100));
        bound.copied[0].number
    };
    assert_eq!(first(&root), 102);
    // Names in the anchors, also in a list, and a REFERENCE that finds nothing.
    root.anchor = Some("<a>=#110;<b>=(#3,#120);".to_owned());
    assert_eq!(first(&root), 121);
    root.reference = Some("#91=<part.stp#place>;#130=<part.stp#lost>;".to_owned());
    assert_eq!(first(&root), 131);
}

/// Numbers end at `u64::MAX`. A placement that needs more than are left is a finding, and one that
/// needs fewer is still supplied.
#[test]
fn a_root_without_free_numbers_is_said() {
    let mut root = root();
    let far = Instance::simple("DIRECTION", vec![]);
    let far = DataSection::new(None, vec![(u64::MAX - 2, far)]).0;
    root.sections.push(far);
    root.reference =
        Some("#91=<part.stp#place>;#92=<part.stp#axis>;#93=<part.stp#tip>;".to_owned());
    let other = member(
        "<place>=#42;<axis>=#46;<tip>=#43;",
        &format!("{TURNED_PLACE}#46=AXIS1_PLACEMENT('',#43,#44);"),
    );
    let delivery = delivery(&root, &[("part.stp", &other)]);
    let bound = bind(&delivery);
    let want = Finding {
        source: 91,
        document: "part.stp",
        id: 42,
        problem: Problem::NoFreeNumber,
    };
    assert_eq!(bound.findings, [want]);
    let numbers: Vec<_> = bound.copied.iter().map(|c| (c.number, c.id)).collect();
    assert_eq!(numbers, [(u64::MAX - 1, 43), (u64::MAX, 44)]);
    assert!(bound.exchange.get(91).is_none());
    assert!(bound.exchange.get(92).is_some() && bound.exchange.get(93).is_some());
}

#[test]
fn the_other_calls_still_refuse_a_placement() {
    let (root, other) = (root(), member("<place>=#42;", TURNED_PLACE));
    let delivery = delivery(&root, &[("part.stp", &other)]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let want = Finding {
        source: 91,
        document: "part.stp",
        id: 42,
        problem: Problem::WrongType("AXIS2_PLACEMENT_3D"),
    };
    let points = delivery.bind_points(&mut budget, &stop).unwrap();
    let both = delivery.bind_points_and_directions(&mut budget, &stop);
    for bound in [points, both.unwrap()] {
        assert_eq!((bound.findings, bound.copied), (vec![want], vec![]));
    }
}

/// The names of all that is copied count, each once. The one that passes the limit is named, and
/// what comes after it is still supplied.
#[test]
fn a_name_past_the_limit_leaves_the_placement_out() {
    let mut root = root();
    root.reference = Some("#91=<part.stp#a>;#92=<part.stp#b>;#93=<part.stp#c>;".to_owned());
    let named = |entity: &str, name: String, rest: Vec<Param>| {
        let name = core::iter::once(Param::Str(name));
        Instance::simple(entity, name.chain(rest).collect())
    };
    let up = || {
        vec![Param::List(vec![
            Param::Real(0.),
            Param::Real(0.),
            Param::Real(1.),
        ])]
    };
    let place = |name: &str, axis| {
        let rest = vec![Param::Ref(1), axis, Param::Unset];
        named("AXIS2_PLACEMENT_3D", name.to_owned(), rest)
    };
    let mut other = member("<a>=#11;<b>=#12;<c>=#13;", "");
    let data = vec![
        (
            1,
            named("CARTESIAN_POINT", "n".repeat(MAX_EXTERNAL_TEXT - 2), up()),
        ),
        (2, named("DIRECTION", "xx".to_owned(), up())),
        (11, place("a", Param::Unset)),
        (12, place("", Param::Ref(2))),
        (13, place("c", Param::Unset)),
    ];
    other.sections.push(DataSection::new(None, data).0);
    let delivery = delivery(&root, &[("part.stp", &other)]);
    let bound = bind(&delivery);
    let past = Finding {
        source: 92,
        document: "part.stp",
        id: 2,
        problem: Problem::NameLimit,
    };
    assert_eq!(bound.findings, [past]);
    assert_eq!(bound.copied.len(), 1);
    assert!(bound.exchange.get(91).is_some() && bound.exchange.get(93).is_some());
}

/// A cylinder written as two files, whose surface's placement gets an anchor. The root puts a block
/// there: through part.stp to the point in points.stp. It is where the coordinates of the cylinder
/// written as one file put it.
#[test]
fn the_placement_of_a_split_delivery_is_read_from_both_of_its_files() {
    let turned = "#40=RIGHT_CIRCULAR_CYLINDER('',#41,20.,5.);
#41=AXIS1_PLACEMENT('',#42,#43);
#42=CARTESIAN_POINT('',(2.,3.,5.));
#43=DIRECTION('',(3.,0.,4.));";
    let body = &read(&part(Unit::Mm, "#40", turned)).built[0].body;
    let opts = WriteOptions::default().named("part.stp");
    let written = run(|cx| write_bodies("pin", &[Body::new("pin", body)], &opts, cx)).unwrap();
    let whole = written.clone().into_parts().0.exchange;
    let surfaces = whole
        .instances()
        .filter(|(_, i)| i.name() == "CYLINDRICAL_SURFACE");
    let places: Vec<_> = surfaces
        .filter_map(|(_, i)| i.params()[1].as_ref_id())
        .collect();
    let [place] = places[..] else {
        panic!("{places:?}")
    };
    let (part_file, points, _) = written
        .into_point_files("points.stp", &Stop::new())
        .unwrap();
    let mut other = exchange(&part_file.text);
    other.anchor = Some(format!("<place>=#{place};"));
    let (other, points) = (reopen(&other), exchange(&points.text));
    let root = root();
    let delivery = delivery(&root, &[("part.stp", &other), ("points.stp", &points)]);
    let bound = bind(&delivery);
    assert!(bound.findings.is_empty(), "{:?}", bound.findings);
    let from: Vec<_> = bound.copied.iter().map(|c| c.document).collect();
    assert_eq!(from, ["points.stp", "part.stp", "part.stp"]);

    let units = built(&bound.exchange).read.bodies[0].context.units;
    let is = Reader::new(&bound.exchange, units).placement(91).unwrap();
    let was = Reader::new(&whole, units).placement(place).unwrap();
    assert_eq!(is, was);
    // The axis of the cylinder, by hand.
    let axis = is.axis.unwrap();
    for (got, want) in axis.into_iter().zip([0.6, 0., 0.8]) {
        near(got.abs(), want, 1., "axis");
    }
    let from = [is.origin[0] - 2., is.origin[1] - 3., is.origin[2] - 5.];
    let along = 0.6 * from[0] + 0.8 * from[2];
    let far = from[0] * from[0] + from[1] * from[1] + from[2] * from[2];
    near(
        (far - along * along).max(0.).sqrt(),
        0.,
        1e4,
        "origin on the axis",
    );
    let got = built(&bound.exchange);
    let body = &got.built.iter().find(|b| b.entity == 40).unwrap().body;
    near(measure(body).volume, 6., 6., "volume");
}

/// A file that means its lengths in `units` and places the block by [`TURNED_PLACE`]: a context for
/// each, whose length unit is #`k` and which is #`k + 5`.
fn stating(units: &[(u64, &str)]) -> Exchange {
    let contexts: String = units
        .iter()
        .map(|(k, unit)| {
            let c = k + 5;
            format!(
                "{unit}#{c}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
GLOBAL_UNIT_ASSIGNED_CONTEXT((#{k}))REPRESENTATION_CONTEXT('',''));"
            )
        })
        .collect();
    member(
        "<place>=#42;<tip>=#43;<up>=#44;",
        &format!("{TURNED_PLACE}{contexts}"),
    )
}

const MM: &str = "=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";

/// An inch of `value` units #`of`.
fn inch(id: u64, of: u64, value: f64) -> String {
    let measure = id + 1;
    format!(
        "#{id}=(CONVERSION_BASED_UNIT('INCH',#{measure})LENGTH_UNIT()NAMED_UNIT(*));\
#{measure}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#{of});"
    )
}

/// A file in inches, or one that states no unit, supplies a placement to a root in millimetres, and
/// the other way round. The numbers are read in the root's unit, and there is a note where the two
/// files state different ones.
#[test]
fn a_placement_of_a_file_in_another_unit_is_named_with_both_units() {
    let mm = format!("#200{MM}");
    let inch_mm = format!("#208{MM}{}", inch(200, 208, 25.4));
    let metre = "#209=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
    let inch_m = format!("{metre}{}", inch(200, 209, 0.0254));
    let cubit = "#200=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CUBIT.,.METRE.));".to_owned();
    let nothing: &[f64] = &[];
    for (what, unit, states) in [
        ("mm", Some(&mm), &[1.][..]),
        ("inch of mm", Some(&inch_mm), &[25.4]),
        ("inch of m", Some(&inch_m), &[25.4]),
        ("no size", Some(&cubit), nothing),
        ("no unit", None, nothing),
    ] {
        let units: Vec<_> = unit.map(|u| (200, u.as_str())).into_iter().collect();
        let other = stating(&units);
        for (unit, size) in [(Unit::Mm, 1.), (Unit::Inch, 25.4)] {
            let what = &format!("{what} into {unit:?}");
            let records = TWO_BLOCKS.replace("#91", "#95");
            let root = model(unit, "#40,#100", "#95=<part.stp#place>;", &records);
            let delivery = delivery(&root, &[("part.stp", &other)]);
            let bound = bind(&delivery);
            assert!(bound.findings.is_empty(), "{what}: {:?}", bound.findings);
            match &bound.other_units[..] {
                [] => assert!(states.is_empty() || states == [size], "{what}"),
                [note] => {
                    assert_eq!(note.document, "part.stp", "{what}");
                    assert_ne!(states, [size], "{what}");
                    assert_eq!((note.units.len(), note.root.len()), (1, 1), "{what}");
                    near(note.units[0], states[0], 25.4, what);
                    near(note.root[0], size, 25.4, what);
                }
                more => panic!("{what}: {more:?}"),
            }
            let got = built(&bound.exchange);
            at(block(&got, 40), TURNED_BOX, size, what);
        }
    }
}

/// The note is for each file that a point comes from, by itself or as a location, also through
/// another file. A direction has no unit, and a file with a context in each of two units states both.
#[test]
fn a_note_is_for_a_file_that_supplies_a_length() {
    let inch = format!("#208{MM}{}", inch(200, 208, 25.4));
    let mm = format!("#210{MM}");
    let (inches, both) = (
        stating(&[(200, &inch)]),
        stating(&[(200, &inch), (210, &mm)]),
    );
    let point = "#40=BLOCK('',#42,1.,2.,3.);#42=AXIS2_PLACEMENT_3D('',#91,#92,$);
#43=CARTESIAN_POINT('',(0.,0.,0.));#44=DIRECTION('',(0.,0.,1.));";
    let notes =
        |links: &str, records: &str, others: &[(&str, &Exchange)]| -> Vec<(String, Vec<f64>)> {
            let root = model(Unit::Mm, "#40", links, records);
            let delivery = delivery(&root, others);
            let bound = bind(&delivery);
            assert!(bound.findings.is_empty(), "{links}: {:?}", bound.findings);
            let note = |o: &OtherUnits<'_>| {
                assert_eq!(*o.root, [1.]);
                (o.document.to_owned(), o.units.clone())
            };
            bound.other_units.iter().map(note).collect()
        };
    let named = |name: &str, units: &[f64]| (name.to_owned(), units.to_vec());
    let a = ("a.stp", &inches);
    let b = ("b.stp", &both);
    // The point of one and the direction of the other, either way round.
    assert_eq!(
        notes("#91=<a.stp#tip>;#92=<b.stp#up>;", point, &[a, b]),
        [named("a.stp", &[25.4])]
    );
    assert_eq!(
        notes("#91=<b.stp#tip>;#92=<a.stp#up>;", point, &[a, b]),
        [named("b.stp", &[1., 25.4])]
    );
    let own = point.replace("#91", "#43");
    assert_eq!(notes("#92=<a.stp#up>;", &own, &[a]), []);
    // The placement stands in one file and its location in another, which is the one that means it.
    let mut place = member("<place>=#42;", "#42=AXIS2_PLACEMENT_3D('',#50,$,$);");
    place.reference = Some("#50=<a.stp#tip>;".to_owned());
    let block = "#40=BLOCK('',#91,1.,2.,3.);";
    assert_eq!(
        notes("#91=<c.stp#place>;", block, &[a, ("c.stp", &place)]),
        [named("a.stp", &[25.4])]
    );
}

/// The units of the other file are paid for before they are read.
#[test]
fn a_grant_that_ends_among_the_units_ends_the_binding() {
    let inch = format!("#208{MM}{}", inch(200, 208, 25.4));
    let (root, other) = (root(), stating(&[(200, &inch)]));
    let delivery = delivery(&root, &[("part.stp", &other)]);
    let mut budget = Budget::unlimited();
    let bound = delivery.bind_placements(&mut budget, &Stop::new()).unwrap();
    assert_eq!(bound.other_units.len(), 1);
    let used = budget.used();
    for limit in 0..used {
        assert!(matches!(
            delivery.bind_placements(&mut Budget::new(limit), &Stop::new()),
            Err(Unbound::Exhausted(e)) if e.limit == limit
        ));
    }
    let again = delivery.bind_placements(&mut Budget::new(used), &Stop::new());
    assert_eq!(again.unwrap().other_units, bound.other_units);
}
