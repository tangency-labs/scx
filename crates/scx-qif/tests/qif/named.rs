// Written for solidcorex. Apache-2.0.
//! What a model's document says that a reader could take for something else without a word: each
//! is named, beside the unaltered document, which is read whole.

use scx_qif::read::{Model, Unread};
use scx_qif::{Body, Part};
use scx_step::pmi::{Limits, Record, TargetKind, TargetShape};

use crate::bodies::{self, block};
use crate::read::{names, plain, plate_text, put, read, records, requirements, text_of};
use crate::tree::Node;

/// The plate's document without the white space between its elements.
fn plate() -> String {
    flat(&plate_text())
}

fn flat(text: &str) -> String {
    text.lines().map(str::trim).collect()
}

fn kind(k: &str) -> Unread {
    Unread::Kind(k.to_owned())
}

/// `text` with the first number after the first `list` after `after` made `id`.
fn with_id(text: &str, after: &str, list: &str, id: u32) -> String {
    let start = text.find(after).unwrap();
    let from = start + text[start..].find(list).unwrap() + list.len();
    let from = from + text[from..].find("<Id>").unwrap() + "<Id>".len();
    let to = from + text[from..].find("</Id>").unwrap();
    format!("{}{id}{}", &text[..from], &text[to..])
}

/// `text` with the first `from` after the last `after` made `to`.
fn put_last(text: &str, after: &str, from: &str, to: &str) -> String {
    let k = text.rfind(after).unwrap();
    format!("{}{}", &text[..k], put(&text[k..], after, from, to))
}

/// The numbers of the targets, in the document's order.
fn target_ids(text: &str) -> Vec<u32> {
    let root = Node::read(text);
    root.named("DatumTarget").iter().map(|t| t.id()).collect()
}

/// The ids of the targets read, each on datum A.
fn targets(m: &Model) -> Vec<&str> {
    let all = &m.requirements.pmi.targets;
    assert!(all.iter().all(|t| t.datum == "A"));
    all.iter().map(|t| t.id.as_str()).collect()
}

/// What of a stated tolerance the build does not use is named once for each body, in mm, and the
/// body is read. One of 0.05 mm or less is used whole. A requirement's tolerance has no part in
/// it.
#[test]
fn a_tolerance_beyond_the_builds_is_named_once() {
    let mm = flat(&plain("block", &block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0])));
    let inch = mm
        .replace("<UnitName>mm</UnitName>", "<UnitName>inch</UnitName>")
        .replacen("0.001", "0.0254", 1);
    let id = Node::read(&mm).named("Body")[0].id();
    let on = |text: &str, element: &str, t: &str| {
        let to = format!("<{element} tolerance=\"{t}\" ");
        put(text, "<TopologySet", &format!("<{element} "), &to)
    };
    // The unit, what is stated, and what is named of it.
    for (text, stated, named) in [
        (&mm, "0", None),
        (&mm, "0.000001", None),
        (&mm, "0.04", None),
        (&mm, "0.05", None),
        (&mm, "0.05000000000000001", Some(0.050_000_000_000_000_01)),
        (&mm, "0.2", Some(0.2)),
        (&inch, "0.001", None),
        // The doubles on both sides of 0.05 mm.
        (&inch, "0.001968503937007874", None),
        (
            &inch,
            "0.0019685039370078744",
            Some(0.050_000_000_000_000_01),
        ),
        (&inch, "0.01", Some(0.01 * 25.4)),
    ] {
        for element in ["Vertex", "Edge"] {
            let m = read(&on(text, element, stated));
            assert_eq!(m.bodies.len(), 1, "{element} {stated}");
            assert_eq!(m.bodies[0].id, id);
            assert_eq!(m.bodies[0].entities.len(), 6 + 12 + 8 + 2);
            let said: Vec<_> = m
                .skipped
                .iter()
                .map(|s| (s.id, &s.element, &s.why))
                .collect();
            let why = named.map(|stated| Unread::Accuracy {
                stated,
                applied: 0.05,
            });
            let element = "tolerance".to_owned();
            let want: Vec<_> = why.iter().map(|w| (Some(id), &element, w)).collect();
            assert_eq!(said, want, "{stated}");
        }
    }
    // The greatest of several, once.
    let both = on(&on(&mm, "Vertex", "0.2"), "Edge", "0.3");
    let m = read(&both);
    let why = Unread::Accuracy {
        stated: 0.3,
        applied: 0.05,
    };
    assert_eq!((m.bodies.len(), m.skipped.len()), (1, 1));
    assert_eq!(m.skipped[0].why, why);
    // Also where the body is not built then: a corner far from its edges.
    let gone = put(&both, "<PointSet", "<XYZ>", "<XYZ>70");
    let m = read(&gone);
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped.len(), 2, "{:?}", m.skipped);
    assert_eq!((m.skipped[0].id, &m.skipped[0].why), (Some(id), &why));
    assert_eq!(m.skipped[1].element, "Body");
    // The requirements are what they were.
    let (text, own) = (plate(), read(&plate()));
    let m = read(&on(&text, "Vertex", "0.2"));
    assert_eq!(m.skipped.len(), 1);
    assert_eq!(m.requirements, own.requirements);
}

/// The build's accuracy has a floor too: a body that states less is as one that states nothing.
#[test]
fn a_tolerance_below_the_builds_is_as_none() {
    let text = flat(&plain("block", &block([0.0; 3], [10.0; 3])));
    let small = put(
        &text,
        "<TopologySet",
        "<Vertex ",
        "<Vertex tolerance=\"1e-9\" ",
    );
    let (a, b) = (read(&text), read(&small));
    assert_eq!(b.skipped, []);
    assert_eq!(a.bodies[0].built.raised, b.bodies[0].built.raised);
}

/// The only shell of a solid is outside unless it says it is inside.
#[test]
fn a_sole_inner_shell_is_no_outside() {
    let text = flat(&plain("block", &block([0.0; 3], [1.0; 3])));
    let with = |to: &str| read(&put(&text, "<Shell ", " form=\"OUTER\"", to));
    for said in ["", " form=\"UNKNOWN\"", " form=\"OUTER\""] {
        let m = with(said);
        assert_eq!((m.bodies.len(), m.skipped.len()), (1, 0), "{said}");
    }
    for (said, why) in [
        (" form=\"INNER\"", Unread::Undecided("form")),
        (" form=\"SIDEWAYS\"", kind("SIDEWAYS")),
    ] {
        let m = with(said);
        assert!(m.bodies.is_empty(), "{said}");
        assert_eq!((m.skipped.len(), &m.skipped[0].why), (1, &why));
    }
    // Nor is one of two that both say so.
    let hollow = flat(&plain("hollow", &bodies::hollow()));
    let m = read(&hollow.replace("form=\"OUTER\"", "form=\"INNER\""));
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Undecided("form"));
}

/// Faces are faces and edges are edges where a target's zone lists them, also of one with a
/// place of its own, whose own faces are some of its feature's.
#[test]
fn a_zones_lists_hold_what_they_say() {
    let text = plate();
    let ids = target_ids(&text);
    let root = Node::read(&text);
    let edge = root.named("Edge")[0].id();
    let (area, rectangle) = ("<FeatureZoneAreaIrregular ", "<FeatureZoneAreaRectangular ");
    let start = text.find(area).unwrap();
    let from = start + text[start..].find("<FaceIds").unwrap();
    let to = from + text[from..].find("</FaceIds>").unwrap() + "</FaceIds>".len();
    let faces = &text[from..to];
    let bottom: u32 = faces[faces.find("<Id>").unwrap() + 4..faces.find("</Id>").unwrap()]
        .parse()
        .unwrap();
    let every = root.named("Face");
    let other = every.iter().map(|f| f.id()).find(|f| *f != bottom).unwrap();
    let lost = |text: &str, target: usize, why: Unread| {
        let m = read(text);
        assert_eq!(m.requirements.pmi.targets.len(), 3, "{why:?}");
        let [s] = m.skipped.as_slice() else {
            panic!("{:?}", m.skipped)
        };
        assert_eq!((s.id, &s.why), (Some(ids[target]), &why));
    };
    lost(
        &with_id(&text, area, "<FaceIds", edge),
        2,
        Unread::Reference(edge),
    );
    // Another face than its feature's.
    let odd = Unread::Undecided("FaceIds");
    lost(&with_id(&text, area, "<FaceIds", other), 2, odd.clone());
    // On the placed path.
    let on = |list: &str| {
        put(
            &text,
            rectangle,
            "<Rectangle>",
            &format!("{list}<Rectangle>"),
        )
    };
    let own = |name: &str, id: u32| on(&format!("<{name} n=\"1\"><Id>{id}</Id></{name}>"));
    lost(&own("FaceIds", edge), 1, Unread::Reference(edge));
    lost(&own("FaceIds", other), 1, odd);
    lost(&own("EdgeIds", other), 1, Unread::Reference(other));
    let m = read(&own("FaceIds", bottom));
    assert_eq!(m.skipped, []);
    assert_eq!(m.requirements, read(&text).requirements);
    // A face among the edges of the one on an edge.
    let k = text.rfind("<FeatureZoneCurveLine ").unwrap();
    let last = with_id(&text[k..], "<FeatureZoneCurveLine ", "<EdgeIds", other);
    lost(
        &format!("{}{last}", &text[..k]),
        3,
        Unread::Reference(other),
    );
    // An outline makes less of the faces than all.
    let outline = format!("{faces}<EdgeIds n=\"1\"><Id>{edge}</Id></EdgeIds>");
    lost(&put(&text, area, faces, &outline), 2, kind("EdgeIds"));
}

/// Of two targets of one datum and one id neither is chosen, in either order and whether both
/// can be read or not; the others keep their numbers and marks.
#[test]
fn two_targets_of_one_name_are_both_named() {
    let text = plate();
    let ids = target_ids(&text);
    let all = read(&text);
    assert_eq!(targets(&all), ["1", "2", "3", "4"]);
    let twice = put(&text, "<DatumTargetLabel", ">A2<", ">A1<");
    let end = "</DatumTarget>";
    let a = twice.find("<DatumTarget ").unwrap();
    let b = a + twice[a..].find(end).unwrap() + end.len();
    let c = b + twice[b..].find(end).unwrap() + end.len();
    let turned = [&twice[..a], &twice[b..c], &twice[a..b], &twice[c..]].concat();
    // The first cannot be read at all.
    let broken = put(
        &twice,
        "<FeatureZoneCurveLine ",
        "<StartPoint>",
        "<StartPoint>1 ",
    );
    for (text, order) in [(&twice, [0, 1]), (&turned, [1, 0]), (&broken, [0, 1])] {
        let m = read(text);
        assert_eq!(targets(&m), ["3", "4"]);
        let named: Vec<_> = m.skipped.iter().map(|s| (s.id, s.why.clone())).collect();
        let why = Unread::Undecided("DatumTargetLabel");
        assert_eq!(named, order.map(|k| (Some(ids[k]), why.clone())));
        let number = |k| {
            m.numbers
                .iter()
                .find(|n| n.0 == Record::Target(k))
                .unwrap()
                .1
        };
        assert_eq!([number(0), number(1)], [ids[2], ids[3]]);
        // The mark of the third is on it still.
        let mark = |m: &Model, k| {
            let on = |x: &&scx_qif::Mark| x.record == Record::Target(k);
            m.requirements.marks.iter().find(on).map(|x| x.uuid.clone())
        };
        assert!(mark(&all, 2).is_some());
        assert_eq!(mark(&m, 0), mark(&all, 2));
    }
    // One name on two datums is two targets.
    let m = read(&put(&text, "<DatumTargetLabel", ">A2<", ">AA1<"));
    assert_eq!(targets(&m), ["1", "A1", "3", "4"]);
}

/// A target's line across the plane it lies on is named, not turned into it.
#[test]
fn a_line_out_of_its_plane_is_named() {
    let text = plate();
    let zone = "<FeatureZoneCurveLine ";
    let m = read(&text);
    let TargetKind::Placed { shape, at, .. } = &m.requirements.pmi.targets[0].kind else {
        panic!()
    };
    assert_eq!(*shape, TargetShape::Line { length: 6.0 });
    assert_eq!((at.x().y, at.origin().y), (1.0, 20.0));
    let out = |z: &str| {
        put(
            &text,
            zone,
            "<EndPoint>10 23 0<",
            &format!("<EndPoint>10 23 {z}<"),
        )
    };
    for z in ["8", "-0.001"] {
        let m = read(&out(z));
        assert_eq!(targets(&m), ["2", "3", "4"], "{z}");
        assert_eq!(m.skipped.len(), 1);
        assert_eq!(m.skipped[0].why, Unread::Undecided("Line"));
    }
    // The last digits of what is written are none.
    assert_eq!(read(&out("0.000000001")).skipped, []);
    // Nor is one read that is less than the edge its zone names, which is all a record has.
    let m = read(&put_last(&text, zone, "<StartPoint>40 ", "<StartPoint>41 "));
    assert_eq!(targets(&m), ["1", "2", "3"]);
    assert_eq!(m.skipped[0].why, Unread::Undecided("Line"));
}

/// The limits of a size are compared as they are stated: less the size, two that differ may
/// round to one.
#[test]
fn limits_are_compared_before_the_size_is_taken_off() {
    let text = plate();
    let read_with = |value: &str, of_size: bool, lower: &str, upper: &str| {
        let own = "<DiameterCharacteristicDefinition ";
        let text = put(
            &text,
            own,
            ">0.05</MaxValue>",
            &format!(">{upper}</MaxValue>"),
        );
        let text = put(
            &text,
            own,
            ">-0.02</MinValue>",
            &format!(">{lower}</MinValue>"),
        );
        let text = put(&text, own, ">false</", &format!(">{of_size}</"));
        let target = format!("<TargetValue>{value}</");
        let nominal = "<DiameterCharacteristicNominal ";
        read(&put(&text, nominal, "<TargetValue>8</", &target))
    };
    let all = records(&read(&text));
    let huge = "1.7e308";
    for (value, of_size, lower, upper) in [
        ("8", true, "0.10000000000000002", "0.1"),
        ("8", false, "0.10000000000000002", "0.1"),
        // One double, and still the wrong way round.
        ("8", false, "0.10000000000000001", "0.1"),
        // More digits than 128 bits hold.
        (
            "8",
            false,
            "0.10000000000000002000000000000000000000000",
            "0.1",
        ),
        (
            "8",
            false,
            "0.10000000000000001000000000000000000000000",
            "0.1",
        ),
        (
            "8",
            false,
            "-0.1",
            "-0.1000000000000000000000000000000000000001",
        ),
        ("8", true, "7", "6"),
        ("8", false, "7", "6"),
        // No deviation from the size that is a number.
        (huge, true, "-1.7e308", huge),
        ("-8", false, "-0.02", "0.05"),
    ] {
        let m = read_with(value, of_size, lower, upper);
        assert_eq!(records(&m), all - 1, "{value} {of_size} {lower} {upper}");
        let why = Unread::Number;
        assert!(names(&m, "DiameterCharacteristicNominal", &why));
    }
    for (of_size, lower, upper, want) in [
        (true, "0.1", "0.10000000000000002", [-7.9, -7.9]),
        (true, "7.5", "8.25", [-0.5, 0.25]),
        (false, "-0.5", "0.25", [-0.5, 0.25]),
        (false, "0.25", "0.25", [0.25, 0.25]),
        (false, "0.1", "0.10000000000000001", [0.1, 0.1]),
        (
            false,
            "0.1",
            "0.1000000000000000000000000000000000000001",
            [0.1, 0.1],
        ),
        (
            false,
            "0.1000000000000000000000000000000000000000",
            "0.1",
            [0.1, 0.1],
        ),
    ] {
        let m = read_with("8", of_size, lower, upper);
        assert_eq!(m.skipped, []);
        let [lower, upper] = want;
        let limits = m.requirements.pmi.dimensions[0].limits.clone();
        assert_eq!(limits, Some(Limits::Deviations { upper, lower }));
    }
    // Two sizes of which doubles do not hold what they are apart.
    let m = read_with("1e12", true, "1000000000000.01", "1000000000000.02");
    let why = Unread::Undecided("Tolerance");
    assert!(names(&m, "DiameterCharacteristicNominal", &why));
    assert_eq!(records(&m), all - 1);
}

/// Of two units the conversion says which limit is the larger, or nobody does: then there is none.
#[test]
fn limits_in_two_units_are_in_order_or_not_read() {
    let inch = "<OtherUnits n=\"1\"><LinearUnit><SIUnitName>meter</SIUnitName>\
                <UnitName>inch</UnitName><UnitConversion><Factor>0.0254</Factor>\
                </UnitConversion></LinearUnit></OtherUnits></FileUnits>";
    let text = plate().replacen("</FileUnits>", inch, 1);
    let all = records(&read(&text));
    let own = "<DiameterCharacteristicDefinition ";
    let with = |min: &str, max: &str| {
        let t = put(&text, own, "<MaxValue>0.05<", &format!("<MaxValue{max}<"));
        read(&put(
            &t,
            own,
            "<MinValue>-0.02<",
            &format!("<MinValue{min}<"),
        ))
    };
    const INCH: &str = " linearUnit=\"inch\">";
    const MM: &str = " linearUnit=\"mm\">";
    for (min, max) in [
        (format!("{INCH}0.001"), ">0.0255".to_owned()),
        (">0.0253".to_owned(), format!("{INCH}0.001")),
        (format!("{INCH}0"), ">0".to_owned()),
        // The same unit, named or not.
        (format!("{MM}0.1"), ">0.1".to_owned()),
    ] {
        let m = with(&min, &max);
        assert_eq!(
            (records(&m), m.skipped.as_slice()),
            (all, &[][..]),
            "{min} {max}"
        );
    }
    let undecided = Unread::Undecided("Tolerance");
    for (min, max, why) in [
        (
            format!("{INCH}0.001"),
            ">0.0253".to_owned(),
            &Unread::Number,
        ),
        (format!("{INCH}0.001"), ">0.0254".to_owned(), &undecided),
        (
            ">0.02540000000000000001".to_owned(),
            format!("{INCH}0.001"),
            &undecided,
        ),
        (
            format!("{MM}0.10000000000000001"),
            ">0.1".to_owned(),
            &Unread::Number,
        ),
    ] {
        let m = with(&min, &max);
        assert_eq!(records(&m), all - 1, "{min} {max}");
        assert!(
            names(&m, "DiameterCharacteristicNominal", why),
            "{min} {max}"
        );
    }
}

/// A placed target is held against its own ends and corners once it is a frame, in mm however
/// large it is and however far away.
#[test]
fn a_placed_target_ends_where_it_is_written() {
    let text = plate();
    // The first or second target with other elements in its zone; whether it is read, and what is
    // said of it.
    let with = |zone: &str, id: &str, all: &[(&str, &str)]| {
        let mut t = text.clone();
        for (name, to) in all {
            let k = t.find(zone).unwrap();
            let from = k + t[k..].find(&format!("<{name}>")).unwrap() + name.len() + 2;
            let until = from + t[from..].find("</").unwrap();
            t.replace_range(from..until, to);
        }
        let m = read(&t);
        let why: Vec<_> = m.skipped.iter().map(|s| s.why.clone()).collect();
        (targets(&m).contains(&id), why)
    };
    let line = |a: &str, b: &str| {
        let ends = [("StartPoint", a), ("EndPoint", b)];
        with("<FeatureZoneCurveLine ", "1", &ends)
    };
    let not = |name| (false, vec![Unread::Undecided(name)]);
    let whole = (true, vec![]);
    assert_eq!(line("10 17 0", "10 200000017 0"), whole);
    assert_eq!(line("10 17 0", "10 200000017 0.16"), not("Line"));
    assert_eq!(line("10 17 0", "10 200000017 0.00004"), not("Line"));
    assert_eq!(line("536870912 17 0", "536870912 23.25 0"), whole);
    // Doubles there are 0.25 apart.
    let far = "1125899906842624";
    let end = format!("10 {far}");
    let to = "10 1125899906842625.25 0";
    assert_eq!(line(&format!("{end} 0"), to), not("Line"));

    let corner = |of: &[(&str, &str)]| with("<FeatureZoneAreaRectangular ", "2", of);
    assert_eq!(corner(&[("Length", "200000000")]), whole);
    assert_eq!(corner(&[("CornerPoint", "536870912 5 0")]), whole);
    let far = format!("{far} 5 0");
    let far = [("CornerPoint", far.as_str()), ("Length", "1.25")];
    assert_eq!(corner(&far), not("Rectangle"));
    // As square as directions have to be, and 0.09 mm off at the end of this length.
    let lean = [
        ("Width", "200000000"),
        ("LengthDirection", "0 1 0"),
        ("WidthDirection", "1 0.0000000009 0"),
    ];
    assert_eq!(corner(&lean[1..]), whole);
    assert_eq!(corner(&lean), not("Rectangle"));
    // A normal that is the plane's as directions go, and 0.09 mm off at the corners.
    let lean = [
        ("Length", "200000000"),
        ("LengthDirection", "0 1 0.0000000009"),
    ];
    assert_eq!(corner(&lean[1..]), whole);
    assert_eq!(corner(&lean), not("Normal"));
}

/// What else of a requirement was read as something it does not say, or left out without a word:
/// where, what is made of what, the element named and why, and whether the record is lost.
#[test]
fn what_a_requirement_says_beside_its_record_is_named() {
    let text = plate();
    let all = records(&read(&text));
    let own = |k: &str| format!("{k}CharacteristicNominal");
    let of = |k: &str| format!("<{k}CharacteristicDefinition ");
    let end = |k: &str| format!("</{k}CharacteristicDefinition>");
    let before = |what: &str, end: &str| format!("{what}{end}");
    let more = |k: &str, what: &str| (of(k), end(k), before(what, &end(k)));
    let zone = |of: &str, what: &str| format!("<{of}>{what}</{of}>");
    let round = |what: &str| zone("DiametricalZone", what);
    let position = |what: &str| {
        let of = of("Position");
        (of, "<DiametricalZone/>".to_owned(), round(what))
    };
    let fit = |from: &str, to: &str| {
        let after = "<LimitsAndFitsSpecification".to_owned();
        (after, from.to_owned(), to.to_owned())
    };
    let nominal = |k: &str, from: &str, to: &str| {
        let after = format!("<{k}CharacteristicNominal ");
        (after, from.to_owned(), to.to_owned())
    };
    let cases = [
        // A zone to one side of 0 is one to the other side.
        (
            more("SurfaceProfile", "<OuterDisposition>0</OuterDisposition>"),
            own("SurfaceProfile"),
            kind("OuterDisposition"),
            true,
        ),
        // No bonus beyond 0.
        (
            more(
                "Position",
                "<MaximumToleranceValue>0</MaximumToleranceValue>",
            ),
            "MaximumToleranceValue".to_owned(),
            kind("MaximumToleranceValue"),
            false,
        ),
        (
            position("<ElongatedZone>1</ElongatedZone>"),
            own("Position"),
            kind("DiametricalZone"),
            true,
        ),
        (
            position("<ZoneOrientationVector>0 0 1</ZoneOrientationVector>"),
            "ZoneOrientationVector".to_owned(),
            kind("ZoneOrientationVector"),
            false,
        ),
        (
            fit("\"HOLE\"", "\"SHAFT\""),
            own("Diameter"),
            Unread::Undecided("zoneVariance"),
            true,
        ),
        (fit(">H<", ">Hh<"), own("Diameter"), kind("Hh7"), true),
        (
            nominal("Diameter", "</Designator>", "</Designator><Criticality/>"),
            "Criticality".to_owned(),
            kind("Criticality"),
            false,
        ),
        (
            nominal("DistanceBetween", "ONEDIMENSIONAL", "THREEDIMENSIONAL"),
            own("DistanceBetween"),
            Unread::Undecided("AnalysisVector"),
            true,
        ),
        (
            nominal("Flatness", "<Id>", "<xId>1</xId><Id>"),
            own("Flatness"),
            kind("xId"),
            true,
        ),
    ];
    for ((after, from, to), element, why, lost) in cases {
        let m = read(&put(&text, &after, &from, &to));
        assert!(names(&m, &element, &why), "{element}: {:?}", m.skipped);
        assert_eq!(m.skipped.len(), 1, "{element}: {:?}", m.skipped);
        assert_eq!(records(&m), all - usize::from(lost), "{element} {why:?}");
    }
    // What is only yes or no says nothing with 0 as with false.
    let no = "<OffsetZone>0</OffsetZone><OrientationOnly>false</OrientationOnly>";
    let (after, from, to) = more("SurfaceProfile", no);
    assert_eq!(read(&put(&text, &after, &from, &to)).skipped, []);
}

/// Of two datums of one letter neither is read, whichever comes first, and nothing that refers
/// to one of them.
#[test]
fn two_datums_of_one_letter_are_both_named() {
    let text = plate();
    let why = Unread::Undecided("DatumLabel");
    for (from, to, left) in [
        (">B<", ">C<", "A"),
        (">C<", ">B<", "A"),
        (">B<", ">A<", "C"),
    ] {
        let m = read(&put(&text, "<DatumDefinitions", from, to));
        let pmi = &m.requirements.pmi;
        let letters: Vec<&str> = pmi.datums.iter().map(|d| d.letters.as_str()).collect();
        assert_eq!(letters, [left]);
        assert_eq!(m.skipped.iter().filter(|s| s.why == why).count(), 2);
        let refs = pmi.tolerances.iter().flat_map(|t| &t.datums);
        assert!(refs.flat_map(|c| &c.0).all(|d| d.letters == left));
    }
}

/// A round target's own normal is that of the plane it lies on.
#[test]
fn a_round_target_across_its_plane_is_named() {
    let body = bodies::plate();
    let mut r = requirements(&body);
    r.marks.clear();
    r.pmi.targets.truncate(1);
    let TargetKind::Placed { shape, .. } = &mut r.pmi.targets[0].kind else {
        panic!()
    };
    *shape = TargetShape::Circle { diameter: 3.0 };
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(r);
    let text = flat(&text_of(&part).0);
    assert_eq!(read(&text).skipped, []);
    let zone = "<FeatureZoneAreaCircular ";
    let start = text.find(zone).unwrap();
    let from = start + text[start..].find("<Normal>").unwrap();
    let to = from + text[from..].find("</Normal>").unwrap();
    let m = read(&format!("{}<Normal>1 0 0{}", &text[..from], &text[to..]));
    assert!(m.requirements.pmi.targets.is_empty());
    assert_eq!(m.skipped.len(), 1);
    assert_eq!(m.skipped[0].why, Unread::Undecided("Normal"));
}

/// What a body's elements say that the build would not: named, and the body read only where it
/// is the same one.
#[test]
fn what_a_body_says_that_is_not_built_is_named() {
    let text = flat(&plain("block", &block([0.0; 3], [1.0; 3])));
    // Another shell, without faces.
    let empty = put(
        &text,
        "<Shell ",
        "</Shell>",
        "</Shell><Shell id=\"4000000\"/>",
    );
    let empty = put(&empty, "<ShellIds", "<Id>", "<Id>4000000</Id><Id>");
    let m = read(&empty);
    assert_eq!((m.bodies.len(), m.skipped.len()), (1, 1), "{:?}", m.skipped);
    assert_eq!(
        (m.skipped[0].id, &m.skipped[0].why),
        (Some(4_000_000), &Unread::NoItems)
    );
    let form = |to: &str| read(&put(&text, "<Body ", "form=\"SOLID\"", to));
    for (to, why) in [
        ("form=\"WIRE\"", Unread::Undecided("form")),
        ("form=\"LUMP\"", kind("LUMP")),
    ] {
        let m = form(to);
        assert!(m.bodies.is_empty());
        assert_eq!(m.skipped[0].why, why);
    }
    assert_eq!(form("form=\"MIXED\"").bodies.len(), 1);
    // A part's lists of what is not there.
    let list = "<CharacteristicNominalIds n=\"1\"><Id>4000000</Id></CharacteristicNominalIds>";
    let m = read(&put(
        &text,
        "<PartSet",
        "<BodyIds",
        &format!("{list}<BodyIds"),
    ));
    assert_eq!(m.bodies.len(), 1);
    assert_eq!(m.skipped.len(), 1);
    let why = Unread::Reference(4_000_000);
    assert!(names(&m, "CharacteristicNominalIds", &why));
}

/// An ellipse whose axis is not in its plane, and a face without loops on part of a sphere, are
/// not made into others.
#[test]
fn a_curve_or_sphere_that_would_be_another_is_not_built() {
    let text = flat(&plain("mitred", &bodies::mitred()));
    assert_eq!(read(&text).bodies.len(), 1);
    let conic = text.find("<ArcConic13Core ").unwrap();
    let from = conic + text[conic..].find("<DirBeg>").unwrap() + "<DirBeg>".len();
    let to = from + text[from..].find("</DirBeg>").unwrap();
    let normal = conic + text[conic..].find("<Normal>").unwrap() + "<Normal>".len();
    let normal = &text[normal..normal + text[normal..].find('<').unwrap()];
    let numbers = |t: &str| -> Vec<f64> { t.split(' ').map(|x| x.parse().unwrap()).collect() };
    let axis = numbers(&text[from..to]);
    let tilted: Vec<String> = axis
        .iter()
        .zip(numbers(normal))
        .map(|(x, n)| (0.8 * x + 0.6 * n).to_string())
        .collect();
    let m = read(&format!(
        "{}{}{}",
        &text[..from],
        tilted.join(" "),
        &text[to..]
    ));
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Undecided("DirBeg"));

    let ball = flat(&plain("ball", &bodies::ball(&bodies::tilted(), 2.5)));
    let from = ball.find("<LoopIds n=\"1\">").unwrap();
    let to = from + ball[from..].find("</LoopIds>").unwrap() + "</LoopIds>".len();
    let bare = format!("{}{}", &ball[..from], &ball[to..]);
    assert_eq!(read(&bare).bodies.len(), 1);
    let from = bare.find("<DomainLatitude>").unwrap();
    let to = from + bare[from..].find(' ').unwrap();
    let half = format!("{}<DomainLatitude>0{}", &bare[..from], &bare[to..]);
    let m = read(&half);
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Undecided("LoopIds"));
}
