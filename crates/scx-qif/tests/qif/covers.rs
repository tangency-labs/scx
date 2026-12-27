// Written for solidcorex. Apache-2.0.
//! What is lost when a record is made of a statement has to be what the document says elsewhere:
//! the line or circle beside a datum target's edges, the sweep of a sphere without loops, and
//! what a list says twice. Each is beside the unaltered document, which is read whole.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity};
use scx_qif::read::{Model, Unread};
use scx_qif::{Body, Part, Requirements};
use scx_step::pmi::{Datum, Item, Measured, On, Pmi, Target, TargetKind};

use crate::bodies::{self, V, ball, block, cut, cylinder, frame, run};
use crate::read::{plain, plate_text, put, read, text_of};
use crate::tree::Node;

fn flat(text: &str) -> String {
    text.lines().map(str::trim).collect()
}

fn undecided(m: &Model) -> Vec<Unread> {
    m.skipped.iter().map(|s| s.why.clone()).collect()
}

/// `text` with the first element `name` after the last `after` made `to`.
fn swap(text: &str, after: &str, name: &str, to: &str) -> String {
    let k = text.rfind(after).unwrap();
    let from = k + text[k..].find(&format!("<{name}")).unwrap();
    let end = format!("</{name}>");
    let until = from + text[from..].find(&end).unwrap() + end.len();
    format!("{}{to}{}", &text[..from], &text[until..])
}

fn ids(name: &str, ids: &[u32]) -> String {
    let each: String = ids.iter().map(|i| format!("<Id>{i}</Id>")).collect();
    format!("<{name} n=\"{}\">{each}</{name}>", ids.len())
}

fn list(v: V) -> String {
    format!("{} {} {}", v[0], v[1], v[2])
}

fn line(a: V, b: V) -> String {
    let (a, b) = (list(a), list(b));
    format!("<Line><StartPoint>{a}</StartPoint><EndPoint>{b}</EndPoint></Line>")
}

fn circle(centre: V, diameter: f64, normal: V) -> String {
    let (c, n) = (list(centre), list(normal));
    format!(
        "<Circle><Diameter>{diameter}</Diameter><CenterPoint>{c}</CenterPoint>\
         <Normal>{n}</Normal></Circle>"
    )
}

fn union(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
}

/// The edges whose two ends and middle are all where `at` says.
fn edges(b: &Brep, at: impl Fn(V) -> bool) -> Vec<EdgeId> {
    let there = |e: &scx_brep::Edge<'_>| {
        let all = [e.start().point(), e.end().point(), e.middle().unwrap()];
        all.iter().all(|p| at([p.x, p.y, p.z]))
    };
    b.edges().filter(there).map(|e| e.id()).collect()
}

/// The document of `body` with one target, on its edge `first`, and the numbers of its edges.
fn on_edge(body: &Brep, first: EdgeId) -> (String, impl Fn(EdgeId) -> u32) {
    let on = |item| On { body: 0, item };
    let face = body.faces().next().unwrap().id();
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".to_owned(),
            items: vec![on(Item::Face(face))],
        }],
        targets: vec![Target {
            datum: "A".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Curve(vec![on(Item::Edge(first))]),
        }],
        ..Pmi::default()
    };
    let marks = Vec::new();
    let part = Part::new("P", vec![Body::new("P", body)]).requiring(Requirements { pmi, marks });
    let (text, entities) = text_of(&part);
    let number = move |e: EdgeId| {
        let own = entities.iter().find(|x| x.entity == Entity::Edge(e));
        own.unwrap().id
    };
    (flat(&text), number)
}

/// How many edges the one target is read on, or why it is not.
fn target(text: &str) -> Result<usize, Vec<Unread>> {
    let m = read(text);
    assert_eq!(m.bodies.len(), 1);
    match m.requirements.pmi.targets.as_slice() {
        [t] => {
            assert_eq!(m.skipped, []);
            let TargetKind::Curve(on) = &t.kind else {
                panic!("{:?}", t.kind)
            };
            Ok(on.len())
        }
        _ => Err(undecided(&m)),
    }
}

const LINE: &str = "<FeatureZoneCurveLine ";
const CIRCLE: &str = "<FeatureZoneCurveCircular ";

/// The line beside a target's edge has to be the edge, however often the list has that, and
/// whatever accuracy another element of the body states.
#[test]
fn a_targets_line_is_its_edge() {
    let text = flat(&plate_text());
    let whole = read(&text);
    let k = text.rfind(LINE).unwrap();
    let id = Node::read(&text)
        .named("FeatureZoneCurveLine")
        .last()
        .unwrap()
        .at("EdgeIds")
        .ids()[0];
    let with = |x: &str, n: usize| {
        let t = format!(
            "{}{}",
            &text[..k],
            put(
                &text[k..],
                LINE,
                "<StartPoint>40 ",
                &format!("<StartPoint>{x} ")
            )
        );
        swap(&t, LINE, "EdgeIds", &ids("EdgeIds", &vec![id; n]))
    };
    let loose = |t: &str| put(t, "<TopologySet", "<Vertex ", "<Vertex tolerance=\"0.05\" ");
    for n in [1, 2, 3] {
        for x in ["40", "40.0", "40.000001", "39.999999"] {
            let m = read(&with(x, n));
            assert_eq!(m.skipped, [], "{x} {n}");
            assert_eq!(m.requirements, whole.requirements, "{x} {n}");
        }
        for x in ["40.04", "39.96", "40.0004", "40.0001", "41", "-40"] {
            for t in [with(x, n), loose(&with(x, n))] {
                let m = read(&t);
                assert_eq!(m.requirements.pmi.targets.len(), 3, "{x} {n}");
                assert_eq!(undecided(&m), [Unread::Undecided("Line")], "{x} {n}");
            }
        }
    }
}

/// A line over several edges is all of them, one after another: not one of them, nor a line with
/// a gap.
#[test]
fn a_targets_line_over_several_edges_is_all_of_them() {
    // The lower edge of the one block is half on top of the other.
    let body = union(
        &block([0.0; 3], [10.0; 3]),
        &block([5.0, -5.0, -5.0], [10.0, 10.0, 5.0]),
    );
    let along = edges(&body, |p| {
        p[1].abs() < 1e-9 && p[2].abs() < 1e-9 && p[0] < 10.0 + 1e-9
    });
    assert_eq!(along.len(), 2);
    let (text, number) = on_edge(&body, along[0]);
    assert_eq!(target(&text), Ok(1));
    let [a, b] = [number(along[0]), number(along[1])];
    let with = |of: &[u32], from: f64, to: f64| {
        let t = swap(&text, LINE, "EdgeIds", &ids("EdgeIds", of));
        target(&swap(
            &t,
            LINE,
            "Line",
            &line([from, 0.0, 0.0], [to, 0.0, 0.0]),
        ))
    };
    let not = Err(vec![Unread::Undecided("Line")]);
    assert_eq!(with(&[a, b], 0.0, 10.0), Ok(2));
    assert_eq!(with(&[b, a, b], 10.0, 0.0), Ok(2));
    assert_eq!(with(&[a], 0.0, 10.0), not);
    assert_eq!(with(&[a, b], 0.0, 5.0), not);
    assert_eq!(with(&[a, b], 0.0, 10.04), not);
    // Two edges of a block on one line, with a slot between them.
    let body = cut(
        &block([0.0; 3], [10.0; 3]),
        &block([4.0, -1.0, 8.0], [2.0, 12.0, 4.0]),
    );
    let along = edges(&body, |p| p[1].abs() < 1e-9 && (p[2] - 10.0).abs() < 1e-9);
    assert_eq!(along.len(), 2);
    let (text, number) = on_edge(&body, along[0]);
    let both = ids("EdgeIds", &[number(along[0]), number(along[1])]);
    let t = swap(&text, LINE, "EdgeIds", &both);
    let t = swap(&t, LINE, "Line", &line([0.0, 0.0, 10.0], [10.0, 0.0, 10.0]));
    assert_eq!(target(&t), not);
}

/// How far away a body stands along one axis is no reason to take a line or circle for another
/// along the others.
#[test]
fn a_target_far_away_is_held_to_the_same_accuracy() {
    let far = 536_870_912.0;
    for h in [0.0, 1000.0, far] {
        let body = block([0.0, 0.0, h], [10.0; 3]);
        let own = edges(&body, |p| p[1].abs() < 1e-9 && p[2] == h);
        let (text, _) = on_edge(&body, own[0]);
        let with = |y: f64| target(&swap(&text, LINE, "Line", &line([0.0, y, h], [10.0, y, h])));
        assert_eq!(target(&text), Ok(1), "{h}");
        assert_eq!(with(0.0), Ok(1), "{h}");
        assert_eq!(with(0.000015), Ok(1), "{h}");
        assert_eq!(with(0.000025), Err(vec![Unread::Undecided("Line")]), "{h}");

        let pin = cylinder(
            &frame([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            5.0,
            10.0,
        );
        let rim = edges(&pin, |p| p[2] == h);
        let (text, _) = on_edge(&pin, rim[0]);
        let with = |y: f64, diameter: f64| {
            let c = circle([0.0, y, h], diameter, [0.0, 0.0, 1.0]);
            target(&swap(&text, CIRCLE, "Circle", &c))
        };
        let not = Err(vec![Unread::Undecided("Circle")]);
        assert_eq!(target(&text), Ok(1), "{h}");
        assert_eq!(with(0.0, 10.0), Ok(1), "{h}");
        assert_eq!(with(0.000015, 10.0), Ok(1), "{h}");
        assert_eq!(with(0.000025, 10.0), not, "{h}");
        assert_eq!(with(0.0, 10.0000501), not, "{h}");
        // Each alone would do.
        assert_eq!(with(0.000015, 10.00003), not, "{h}");
    }
}

/// What the digits written leave open is taken off number by number: a place that is another in one
/// of them is not made the same by how few digits all have. What they do leave open is named.
#[test]
fn few_digits_explain_no_other_number() {
    let with = |width: f64, from: &str, to: &str| {
        let body = block([0.0; 3], [width, 10.0, 10.0]);
        let own = edges(&body, |p| p[1].abs() < 1e-9 && p[2].abs() < 1e-9);
        let (text, _) = on_edge(&body, own[0]);
        let line = format!("<Line><StartPoint>{from}</StartPoint><EndPoint>{to}</EndPoint></Line>");
        let m = read(&swap(&text, LINE, "Line", &line));
        (m.requirements.pmi.targets.len(), undecided(&m))
    };
    let why = vec![Unread::Undecided("Line")];
    for y in ["0.01", "0.0001", "-0.01"] {
        let ends = [format!("0 {y} 0"), format!("10 {y} 0")];
        assert_eq!(with(10.0, &ends[0], &ends[1]), (0, why.clone()), "{y}");
    }
    // The edge is as long as four decimals write it, and as two do.
    assert_eq!(with(10.00004, "0 0 0", "10.0000 0 0"), (1, why.clone()));
    assert_eq!(with(10.004, "0 0 0", "10.00 0 0"), (1, why.clone()));
    assert_eq!(with(10.004, "0 0 0", "10.0000 0 0"), (0, why.clone()));
    // Further than anything is read with, whatever is written.
    assert_eq!(with(10.06, "0 0 0", "10 0 0"), (0, why));
}

/// A circle that leans has its rim off by the chord of the turn, not by its height alone, and its
/// centre and size have the same allowance.
#[test]
fn a_circle_that_leans_is_measured_at_its_rim() {
    let with = |radius: f64, centre: V, diameter: f64, degrees: f64| {
        let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let pin = cylinder(&up, radius, 1.0);
        let rim = edges(&pin, |p| p[2] == 0.0);
        let (text, _) = on_edge(&pin, rim[0]);
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let to = circle(centre, diameter, [s, 0.0, c]);
        target(&swap(&text, CIRCLE, "Circle", &to))
    };
    let not = Err(vec![Unread::Undecided("Circle")]);
    let o = [0.0; 3];
    for degrees in [0.0, 0.01, 179.99, 180.0] {
        assert_eq!(with(0.06, o, 0.12, degrees), Ok(1), "{degrees}");
    }
    for degrees in [0.03, 55.0, 66.0, 90.0, 125.0] {
        assert_eq!(with(0.06, o, 0.12, degrees), not, "{degrees}");
    }
    // The same the other way: the pin leans, and the circle says so little of its normal that its
    // digits rule nothing out.
    for degrees in [0.0_f64, 55.0, 66.0] {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let pin = cylinder(&frame([0.0; 3], [s, 0.0, c], [0.0, 1.0, 0.0]), 0.06, 1.0);
        let rim = edges(&pin, |p| (p[0] * s + p[2] * c).abs() < 1e-9);
        let (text, _) = on_edge(&pin, rim[0]);
        let to = circle(o, 0.12, [0.0, 0.0, 1.0]);
        let want = if degrees == 0.0 { Ok(1) } else { not.clone() };
        assert_eq!(
            target(&swap(&text, CIRCLE, "Circle", &to)),
            want,
            "{degrees}"
        );
    }
    // 1.05e-5 mm of turn, 6e-6 of place and 5e-6 of size: any two of them would do.
    let (y, d) = ([0.0, 0.000006, 0.0], 0.12001);
    assert_eq!(with(0.06, y, d, 0.0), Ok(1));
    assert_eq!(with(0.06, o, d, 0.01), Ok(1));
    assert_eq!(with(0.06, y, 0.12, 0.01), Ok(1));
    assert_eq!(with(0.06, y, d, 0.01), not);
}

/// How large a normal is written says nothing: with few digits it leaves as much open as they do,
/// in the ordinary range of doubles and at both ends of it, and with many the chord of its turn is
/// what is left.
#[test]
fn a_normals_digits_are_those_of_its_direction() {
    // A pin of this radius that leans, and a circle that is its lower rim but for the normal.
    let with = |radius: f64, degrees: f64, normal: [&str; 3], power: &str| {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let pin = cylinder(&frame([0.0; 3], [s, 0.0, c], [0.0, 1.0, 0.0]), radius, 1.0);
        let rim = edges(&pin, |p| (p[0] * s + p[2] * c).abs() < 1e-9);
        let (text, _) = on_edge(&pin, rim[0]);
        let normal = normal.map(|x| format!("{x}{power}")).join(" ");
        let to = format!(
            "<Circle><Diameter>{}</Diameter><CenterPoint>0 0 0</CenterPoint>\
             <Normal>{normal}</Normal></Circle>",
            2.0 * radius
        );
        let m = read(&swap(&text, CIRCLE, "Circle", &to));
        (m.requirements.pmi.targets.len(), undecided(&m))
    };
    let why = vec![Unread::Undecided("Circle")];
    for power in ["", "e-162", "e-200", "e-319", "e162", "e200", "e307"] {
        let z = |x| [x, "0.0000", "1.0000"];
        assert_eq!(with(0.06, 0.0, z("0.0000"), power), (1, vec![]), "{power}");
        for x in ["0.5000", "0.1000", "0.0010"] {
            let found = with(0.06, 0.0, z(x), power);
            assert_eq!(found, (0, why.clone()), "{x} {power}");
        }
        // The rim leans by 0.0349, which one decimal leaves open and two do not.
        let few = with(0.5, 2.0, ["0.0", "0.0", "1.0"], power);
        assert_eq!(few, (1, why.clone()), "{power}");
        let more = with(0.5, 2.0, ["0.00", "0.00", "1.00"], power);
        assert_eq!(more, (0, why.clone()), "{power}");
    }
    // Between the sine, which would do, and the chord.
    let fine = |radius, x| {
        with(
            radius,
            0.0,
            [x, "0.0000000000000000", "1.0000000000000000"],
            "",
        )
    };
    assert_eq!(fine(0.0001, "0.2000000000000000"), (1, vec![]));
    assert_eq!(fine(0.0001, "0.2040000000000000"), (0, why.clone()));
    assert_eq!(fine(0.0001, "0.2100000000000000"), (0, why.clone()));
    assert_eq!(fine(0.06, "0.0003333333000000"), (1, vec![]));
    assert_eq!(fine(0.06, "0.0003333333495000"), (0, why));
}

/// How far a spline is from the chord of its ends, and that from the stated line, have one
/// allowance together.
#[test]
fn a_spline_and_its_chord_have_one_allowance() {
    let body = block([0.0; 3], [10.0; 3]);
    let own = edges(&body, |p| p[1].abs() < 1e-9 && p[2].abs() < 1e-9);
    let (text, number) = on_edge(&body, own[0]);
    let root = Node::read(&text);
    let edge = root
        .named("Edge")
        .into_iter()
        .find(|e| e.id() == number(own[0]))
        .unwrap();
    let curve = edge.at("Curve").ids()[0];
    let start = text.find(&format!("<Segment13 id=\"{curve}\"")).unwrap();
    let end = start + text[start..].find("</Segment13>").unwrap() + "</Segment13>".len();
    let with = |bow: f64, y: f64| {
        let spline = format!(
            "<Nurbs13 id=\"{curve}\"><Nurbs13Core><Order>3</Order>\
             <Knots n=\"6\">0 0 0 1 1 1</Knots><CPs n=\"3\">0 0 0 5 {bow} 0 10 0 0</CPs>\
             </Nurbs13Core></Nurbs13>"
        );
        let t = format!("{}{spline}{}", &text[..start], &text[end..]);
        target(&swap(
            &t,
            LINE,
            "Line",
            &line([0.0, y, 0.0], [10.0, y, 0.0]),
        ))
    };
    let not = Err(vec![Unread::Undecided("Line")]);
    assert_eq!(with(0.0, 0.0), Ok(1));
    assert_eq!(with(0.000015, 0.0), Ok(1));
    assert_eq!(with(0.0, 0.000015), Ok(1));
    assert_eq!(with(0.000015, -0.000015), not);
    // Written finely enough to tell.
    assert_eq!(with(0.000025, 0.0000001), not);
}

/// A chord is not its arc, and a circle is all of the arcs listed: not one of them, nor an
/// ellipse through two of its points.
#[test]
fn a_targets_circle_is_all_of_its_arcs() {
    let up = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    // Half of the pin's lower rim is on a half disc.
    let half = cut(
        &cylinder(&up(-5.0), 8.0, 5.0),
        &block([-10.0, -10.0, -6.0], [10.0, 20.0, 7.0]),
    );
    let body = union(&cylinder(&up(0.0), 5.0, 10.0), &half);
    let round = |z: f64| {
        edges(&body, |p| {
            (p[0] * p[0] + p[1] * p[1] - 25.0).abs() < 1e-8 && (p[2] - z).abs() < 1e-9
        })
    };
    let (rim, arcs) = (round(10.0), round(0.0));
    assert_eq!(rim.len(), 1);
    assert!(arcs.len() > 1);
    let (text, number) = on_edge(&body, rim[0]);
    assert_eq!(target(&text), Ok(1));
    let all: Vec<u32> = arcs.iter().map(|e| number(*e)).collect();
    let with = |of: &[u32], centre: V, diameter: f64, normal: V| {
        let t = swap(&text, CIRCLE, "EdgeIds", &ids("EdgeIds", of));
        target(&swap(
            &t,
            CIRCLE,
            "Circle",
            &circle(centre, diameter, normal),
        ))
    };
    let (o, z) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let not = Err(vec![Unread::Undecided("Circle")]);
    assert_eq!(with(&all, o, 10.0, z), Ok(all.len()));
    assert_eq!(with(&all, o, 10.0, [0.0, 0.0, -1.0]), Ok(all.len()));
    let twice = [all.as_slice(), &all].concat();
    assert_eq!(with(&twice, o, 10.0, z), Ok(all.len()));
    assert_eq!(with(&all[1..], o, 10.0, z), not);
    assert_eq!(with(&all, o, 10.04, z), not);
    assert_eq!(with(&all, [0.0, 0.04, 0.0], 10.0, z), not);
    assert_eq!(with(&all, o, 10.0, [0.0, 0.01, 1.0]), not);
    // The rim above beside them.
    let more = [all.as_slice(), &[number(rim[0])]].concat();
    assert_eq!(with(&more, o, 10.0, z), not);

    let straight = edges(&body, |p| p[0].abs() < 1e-9 && (p[2] + 5.0).abs() < 1e-9);
    let (text, number) = on_edge(&body, straight[0]);
    assert_eq!(target(&text), Ok(1));
    let arc = body.edge(arcs[0]).unwrap();
    let ends = [arc.start().point(), arc.end().point()].map(|p| [p.x, p.y, p.z]);
    let t = swap(&text, LINE, "EdgeIds", &ids("EdgeIds", &[number(arcs[0])]));
    let chord = swap(&t, LINE, "Line", &line(ends[0], ends[1]));
    assert_eq!(target(&chord), Err(vec![Unread::Undecided("Line")]));

    let body = bodies::mitred();
    let rim = edges(&body, |p| p[2].abs() < 1e-9);
    let (text, number) = on_edge(&body, rim[0]);
    assert_eq!(target(&text), Ok(1));
    let ellipse = body
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Ellipse(c),
                ..
            } => Some((number(e.id()), *c)),
            _ => None,
        })
        .unwrap();
    let f = ellipse.1.frame();
    let (o, z) = (f.origin(), f.z());
    let t = swap(&text, CIRCLE, "EdgeIds", &ids("EdgeIds", &[ellipse.0]));
    for diameter in [6.0, 6.0 * std::f64::consts::SQRT_2] {
        let c = circle([o.x, o.y, o.z], diameter, [z.x, z.y, z.z]);
        assert_eq!(target(&swap(&t, CIRCLE, "Circle", &c)), not, "{diameter}");
    }
}

/// A face without loops is the whole sphere where its sweep is, from pole to pole and once
/// round. What is missing or too much counts by its size there, not as an angle; what only the
/// digits written leave open is named.
#[test]
fn a_ball_without_loops_is_all_of_its_sphere() {
    #[derive(PartialEq, Debug)]
    enum Is {
        Whole,
        Named,
        Not,
    }
    use Is::{Named, Not, Whole};
    const S: &str = "-1.5707963267948966";
    const N: &str = "1.5707963267948966";
    const T: &str = "0 6.283185307179586";
    for (radius, cases) in [
        (
            2.5,
            vec![
                (S, N, T, Whole),
                (S, N, "1 7.283185307179586", Whole),
                (S, N, "536870912 536870918.283185307", Whole),
                (S, N, "4503599627370496 4503599627370497", Not),
                (S, N, "-3.141592653589793 3.141592653589793", Whole),
                ("-1.5707963", "1.5707963", "0 6.2831853", Whole),
                ("-1.57", "1.57", T, Named),
                ("0", N, T, Not),
                (S, N, "0 3.141592653589793", Not),
                (S, N, "6.283185307179586 0", Not),
            ],
        ),
        (
            100_000.0,
            vec![
                (S, N, T, Whole),
                (S, N, "0.25 6.533185307179586", Whole),
                ("-1.5707963", "1.5707963", T, Named),
                (S, N, "0 6.2831853", Named),
                ("-1.5708", N, T, Not),
                // 0.09 mm of the meridian missing, and the same too much; at each end.
                ("-1.5707954267948966", N, T, Not),
                ("-1.5707972267948966", N, T, Not),
                (S, "1.5707954267948966", T, Not),
                (S, "1.5707972267948966", T, Not),
                ("-1.5707943267948966", N, T, Not),
                ("-3", N, T, Not),
                (S, "3", T, Not),
                (S, N, "0 6.2831850", Not),
                (S, N, "0 6.2831844", Not),
                // The same from far away, where doubles lose it; and a whole turn there.
                (S, N, "536870912 536870918.2831844", Not),
                (S, N, "4503599627370496 4503599627370497", Not),
                (S, N, "536870912 536870918.283185307", Named),
                (S, N, "536870912 536870918.28318530717958648", Whole),
                (
                    S,
                    N,
                    "4503599627370496 4503599627370502.28318530717958648",
                    Whole,
                ),
                // More digits than are taken off exactly.
                (S, N, "0 6.28318530717958647692528676655900576839433", Whole),
                (
                    S,
                    N,
                    "4503599627370496 4503599627370497.0000000000000000000000001",
                    Not,
                ),
                (S, N, "0 6.2831862", Not),
                (S, N, "0 7", Not),
            ],
        ),
    ] {
        let text = flat(&plain("ball", &ball(&bodies::tilted(), radius)));
        let bare = swap(&text, "<Face ", "LoopIds", "");
        let own = read(&bare);
        assert_eq!(own.bodies.len(), 1);
        for (south, north, turn, is) in cases {
            let t = swap(
                &bare,
                "<Sphere23Core",
                "DomainLatitude",
                &format!("<DomainLatitude>{south} {north}</DomainLatitude>"),
            );
            let t = swap(
                &t,
                "<Sphere23Core",
                "DomainLongitude",
                &format!("<DomainLongitude>{turn}</DomainLongitude>"),
            );
            let m = read(&t);
            let sweep = Unread::Undecided("LatitudeLongitudeSweep");
            let found = if m.bodies.is_empty() {
                assert_eq!(undecided(&m)[0], Unread::Undecided("LoopIds"));
                Not
            } else if m.skipped.iter().any(|s| s.why == sweep) {
                assert_eq!(m.skipped.len(), own.skipped.len() + 1);
                Named
            } else {
                assert_eq!(m.skipped, own.skipped);
                Whole
            };
            assert_eq!(found, is, "{radius}: {south} {north}, {turn}");
        }
    }
}

/// What a list has twice makes no other record of it: one feature twice is no pattern of two and
/// no two ends of a distance, and a datum or target has each of its faces once. Fewer entities
/// than the features' are named as others are.
#[test]
fn what_is_listed_twice_is_there_once() {
    let text = flat(&plate_text());
    let whole = read(&text);
    let (root, records) = (Node::read(&text), &whole.requirements);
    assert_eq!(whole.skipped, []);
    let first = |name: &str, list: &str| root.named(name)[0].at(list).ids();
    let set = |after: &str, name: &str, to: &str| {
        let k = text.find(after).unwrap();
        let until = k + text[k..]
            .find(&format!("</{}", after[1..].trim_end()))
            .unwrap();
        let changed = swap(&text[k..until], after, name, to);
        read(&format!("{}{changed}{}", &text[..k], &text[until..]))
    };

    let list = "FeatureNominalIds";
    let feature = first("DatumDefinition", list)[0];
    let m = set("<DatumDefinition ", list, &ids(list, &[feature, feature]));
    assert_eq!((m.skipped.as_slice(), &m.requirements), (&[][..], records));

    let face = first("FeatureZoneAreaIrregular", "FaceIds")[0];
    let to = ids("FaceIds", &[face, face]);
    let m = set("<FeatureZoneAreaIrregular ", "FaceIds", &to);
    assert_eq!((m.skipped.as_slice(), &m.requirements), (&[][..], records));

    let size = first("DiameterCharacteristicNominal", list)[0];
    let nominal = "<DiameterCharacteristicNominal ";
    let m = set(nominal, list, &ids(list, &[size, size]));
    assert_eq!(undecided(&m), [Unread::Undecided(list)]);
    let dimensions = records.pmi.dimensions.len();
    assert_eq!(m.requirements.pmi.dimensions.len(), dimensions - 1);

    let pair = "FeatureNominalPairs";
    let one = root.named("DistanceBetweenCharacteristicNominal")[0].at(pair);
    let id = &one.named("FirstFeature")[0].text;
    let to = format!("<SecondFeature>{id}</SecondFeature>");
    let m = set(
        "<DistanceBetweenCharacteristicNominal ",
        "SecondFeature",
        &to,
    );
    assert_eq!(undecided(&m), [Unread::Undecided(pair)]);

    // The pattern of two features, with the entities of one.
    let pattern = |m: &Measured<On>| matches!(m, Measured::Pattern { .. });
    assert!(records.pmi.dimensions.iter().any(|d| pattern(&d.measured)));
    let several = root
        .named("RadiusCharacteristicNominal")
        .into_iter()
        .find(|n| n.at(list).ids().len() > 1)
        .unwrap();
    let after = format!("<RadiusCharacteristicNominal id=\"{}\"", several.id());
    let entity = by_id(&root, several.at(list).ids()[0])
        .at("EntityInternalIds")
        .ids()[0];
    let end = format!("</{list}>");
    let to = format!("{end}{}", ids("EntityInternalIds", &[entity]));
    let m = read(&put(&text, &after, &end, &to));
    assert_eq!(undecided(&m), [Unread::Undecided("EntityInternalIds")]);
    assert_eq!(&m.requirements, records);
}

fn by_id(root: &Node, id: u32) -> &Node {
    let all = root.all().into_iter();
    all.filter(|n| n.given("id").is_some())
        .find(|n| n.id() == id)
        .unwrap()
}
