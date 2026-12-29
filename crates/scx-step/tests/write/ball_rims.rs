// Written for solidcorex. Apache-2.0.
//! A ball whose holes lie across its seam (#417): its face is written bounded by a pole and by
//! each hole's rim, and its seam, which no edge of the solid is, stays out of the file. The truths
//! are closed forms. Off a ball of radius `R`, a flat `h` deep takes the cap `pi h^2 (3R - h)/3`,
//! `2 pi R h` of its sphere, and gives a disc; a bore of radius `r` towards the centre takes the
//! cap over its rim and the cylinder below it, down to its floor.

use super::*;
use scx_brep::{EdgeId, EdgeShape, VertexId};
use scx_step::pmi::{Datum, Item, On, Pmi};
use scx_surface::Surface;

#[path = "ball_bodies.rs"]
mod ball_bodies;
pub(crate) use ball_bodies::in_inches;

const X: V = [1.0, 0.0, 0.0];

/// What is taken off a ball, about the line from its centre along `way` (a unit vector).
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// A flat across `way`, `at` mm from the centre.
    Flat { way: V, at: f64 },
    /// A bore of radius `r` from the outside down to `floor` mm from the centre.
    Bore { way: V, r: f64, floor: f64 },
    /// A bore right through.
    Through { way: V, r: f64 },
}

impl Cut {
    fn bore(way: V, r: f64) -> Self {
        Self::Bore { way, r, floor: 5.0 }
    }

    /// The volume and the area it takes off a ball of radius `ball`.
    fn takes(self, ball: f64) -> (f64, f64) {
        let cap = |h: f64| (PI * h * h * (3.0 * ball - h) / 3.0, TAU * ball * h);
        let high = |r: f64| (ball * ball - r * r).sqrt();
        match self {
            Self::Flat { at, .. } => {
                let (v, a) = cap(ball - at);
                (v, a - PI * (ball * ball - at * at))
            }
            Self::Bore { r, floor, .. } => {
                let ((v, a), long) = (cap(ball - high(r)), high(r) - floor);
                (v + PI * r * r * long, a - TAU * r * long - PI * r * r)
            }
            Self::Through { r, .. } => {
                let (v, a) = cap(ball - high(r));
                let long = high(r);
                (2.0 * (v + PI * r * r * long), 2.0 * (a - TAU * r * long))
            }
        }
    }

    fn tool(self, ball: f64) -> Brep {
        let rod = |way: V, r: f64, from: f64, long: f64| {
            let f = frame(way.map(|c| c * from), way, square(way));
            scx_make::cylinder(&f, mm(r), mm(long), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body
        };
        match self {
            Self::Flat { way, at } => rod(way, 2.0 * ball, at, 2.0 * ball),
            Self::Bore { way, r, floor } => rod(way, r, floor, 2.0 * ball),
            Self::Through { way, r } => rod(way, r, -2.0 * ball, 4.0 * ball),
        }
    }

    /// The caps of the unit sphere it takes: the middle of each and its angular radius.
    fn caps(self, ball: f64) -> Vec<(V, f64)> {
        match self {
            Self::Flat { way, at } => vec![(way, fmath::acos(at / ball))],
            Self::Bore { way, r, .. } => vec![(way, fmath::asin(r / ball))],
            Self::Through { way, r } => [way, way.map(|c| -c)]
                .map(|w| (w, fmath::asin(r / ball)))
                .to_vec(),
        }
    }
}

/// A unit vector square to `z`.
fn square(z: V) -> V {
    unit(cross(z, if z[0].abs() < 0.6 { X } else { [0.0, 1.0, 0.0] }))
}

fn less(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The ball of radius `r` at the origin, its sphere's axis along `z` and its seam towards `x`,
/// less `cuts`; its volume and area.
fn cut_ball(z: V, x: V, r: f64, cuts: &[Cut]) -> (Brep, f64, f64) {
    let whole = ball(&frame([0.0; 3], z, x), r);
    let sphere = (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
    cuts.iter()
        .fold((whole, sphere.0, sphere.1), |(b, v, a), cut| {
            let (dv, da) = cut.takes(r);
            (less(&b, &cut.tool(r)), v - dv, a - da)
        })
}

/// The 24 ways a right-handed frame lies along the coordinate axes, as its `z` and `x`.
fn placements() -> Vec<(V, V)> {
    let ways: Vec<V> = (0..6)
        .map(|i| {
            let mut v = [0.0; 3];
            v[i / 2] = if i % 2 == 0 { 1.0 } else { -1.0 };
            v
        })
        .collect();
    ways.iter()
        .flat_map(|&z| ways.iter().map(move |&x| (z, x)))
        .filter(|&(z, x)| dot(z, x) == 0.0)
        .collect()
}

/// Whether a cap lies on the seam of the sphere with axis `z` and seam towards `x`, and none on a
/// pole: said from the caps alone.
fn across_the_seam(z: V, x: V, caps: &[(V, f64)]) -> bool {
    let to_pole = |w: V| fmath::acos(dot(w, z).abs().min(1.0));
    let to_seam = |w: V| {
        if dot(w, x) > 0.0 {
            fmath::asin(dot(w, cross(z, x)).abs())
        } else {
            to_pole(w)
        }
    };
    caps.iter().all(|&(w, wide)| to_pole(w) > wide)
        && caps.iter().any(|&(w, wide)| to_seam(w) < wide)
}

/// The edges of `b`'s sphere faces that one face has on both its sides, and those edges' ends on
/// the sphere's axis `z`.
fn seams(b: &Brep, z: V) -> (Vec<EdgeId>, Vec<VertexId>) {
    let mut seam: Vec<EdgeId> = Vec::new();
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
    {
        for u in f.loops().flat_map(|l| l.uses()) {
            let e = u.edge();
            let twice = e.fins().len() == 2 && e.fins().all(|n| n.face == f.id());
            if twice
                && matches!(e.geometry().shape, EdgeShape::Curve { .. })
                && !seam.contains(&e.id())
            {
                seam.push(e.id());
            }
        }
    }
    let on_axis = |v: &VertexId| {
        let p = b.vertex(*v).unwrap().point();
        let off = cross(z, [p.x, p.y, p.z]);
        dot(off, off).sqrt() < 1e-9
    };
    let mut poles: Vec<VertexId> = seam
        .iter()
        .flat_map(|&e| b.edge(e).unwrap().ends())
        .filter(on_axis)
        .collect();
    poles.sort_unstable();
    poles.dedup();
    (seam, poles)
}

/// Reads `text` back: one body without a finding, with `faces` faces and this volume and area.
fn reads_as(text: &str, faces: usize, volume: f64, area: f64, what: &str) -> (Exchange, Brep) {
    let (ex, imp) = read_back(text);
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    let built = &imp.built[0];
    assert!(
        built.findings.list.is_empty(),
        "{what}: {:?}",
        built.findings
    );
    assert_eq!(built.body.faces().count(), faces, "{what}");
    let (v, a, _) = measure(&built.body);
    assert!(
        (v / volume - 1.0).abs() < 1e-7,
        "{what}: volume {v}, not {volume}"
    );
    assert!(
        (a / area - 1.0).abs() < 1e-7,
        "{what}: area {a}, not {area}"
    );
    (ex, built.body.clone())
}

/// `body` written with a datum on `item`, so that the file has the edge or vertex it names.
fn with_datum(body: &Brep, item: Item) -> Written {
    let pmi = Pmi {
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![On { body: 0, item }],
        }],
        ..Pmi::default()
    };
    let part = Part {
        name: "Part",
        bodies: vec![Body::new("Ball", body)],
        pmi,
        ..Part::default()
    };
    run(|cx| write(&[part], 0, &WriteOptions::default(), cx)).unwrap()
}

/// `text` with every `EDGE_LOOP` started `k` edges later.
fn started(text: &str, k: usize) -> String {
    let open = "EDGE_LOOP('',(";
    text.split_inclusive('\n')
        .map(|line| {
            let Some(from) = line.find(open).map(|i| i + open.len()) else {
                return line.to_owned();
            };
            let to = from + line[from..].find(')').unwrap();
            let mut edges: Vec<&str> = line[from..to].split(',').collect();
            let n = edges.len();
            edges.rotate_left(k % n);
            format!("{}{}{}", &line[..from], edges.join(","), &line[to..])
        })
        .collect()
}

/// The most edges an `EDGE_LOOP` of `ex` has.
fn longest(ex: &Exchange) -> usize {
    ex.instances()
        .filter(|(_, e)| e.name() == "EDGE_LOOP")
        .map(|(_, e)| e.params()[1].as_list().unwrap().len())
        .max()
        .unwrap()
}

/// Three ways off the coordinate axes, more than 60 degrees apart.
fn slants() -> [V; 3] {
    [[1.0, 0.3, 0.2], [-1.0, 0.4, 0.2], [0.2, 1.0, -0.3]].map(unit)
}

#[test]
fn a_ball_bored_across_its_seam_is_written_with_a_pole_and_its_rims() {
    in_every_placement(&[
        ("one through", vec![Cut::Through { way: X, r: 3.0 }]),
        ("one", vec![Cut::bore(X, 3.0)]),
        (
            "two",
            vec![Cut::bore(X, 3.0), Cut::bore([-1.0, 0.0, 0.0], 2.0)],
        ),
    ]);
}

#[test]
fn a_ball_bored_at_a_slant_across_its_seam_is_written_with_a_pole_and_its_rims() {
    let [s, t, u] = slants();
    in_every_placement(&[
        ("one", vec![Cut::bore(s, 3.0)]),
        (
            "three",
            vec![Cut::bore(s, 3.0), Cut::bore(t, 2.0), Cut::bore(u, 2.5)],
        ),
    ]);
}

#[test]
fn a_ball_with_flats_across_its_seam_is_written_with_a_pole_and_its_rims() {
    in_every_placement(&[
        ("one flat", vec![Cut::Flat { way: X, at: 6.0 }]),
        (
            "three flats at a slant",
            slants().map(|way| Cut::Flat { way, at: 9.0 }).to_vec(),
        ),
        (
            "through and a flat",
            vec![
                Cut::Through {
                    way: [0.0, 1.0, 0.0],
                    r: 3.0,
                },
                Cut::Flat { way: X, at: 8.0 },
            ],
        ),
    ]);
}

/// Writes a ball with each of `cases` taken off it and reads it back, its sphere's axis and seam
/// in every one of the [`placements`]. A cap on the seam and none on a pole is the new form: the
/// face has a point at the pole along its axis and one bound for each cap, none of them called the
/// outer one, and no edge twice. Everywhere else the file has the seam. Both are read back as the
/// ball they were.
fn in_every_placement(cases: &[(&str, Vec<Cut>)]) {
    let r = 10.5;
    for (name, cuts) in cases {
        let caps: Vec<(V, f64)> = cuts.iter().flat_map(|c| c.caps(r)).collect();
        let mut without = 0;
        for (z, x) in placements() {
            let what = format!("{name}, axis {z:?}, seam {x:?}");
            let (body, volume, area) = cut_ball(z, x, r, cuts);
            let w = written(&body, "Ball");
            let sphere = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Sphere(_)))
                .unwrap()
                .id();
            let (ex, _) = reads_as(
                &w.clone().into_parts().0.text,
                body.faces().count(),
                volume,
                area,
                &what,
            );
            let id = w.faces[0][0].iter().find(|f| f.0 == sphere).unwrap().1;
            let got = face(&ex, id);
            let (seam, _) = seams(&body, z);
            let has = |e: &EdgeId| w.edges[0][0].iter().any(|x| x.0 == *e);
            if across_the_seam(z, x, &caps) {
                without += 1;
                assert_eq!(boundaries(&ex)[0], 1, "{what}");
                assert!(
                    !seam.is_empty() && !seam.iter().any(has),
                    "{what}: a seam's edge is there"
                );
                assert_eq!(got.loops.len(), 1 + caps.len(), "{what}");
                assert!(got.loops.iter().all(|(outer, _)| !outer), "{what}");
                let off = sub(got.loops[0].1[0], z.map(|c| c * r));
                assert!(
                    got.loops[0].1.len() == 1 && dot(off, off).sqrt() < 1e-9,
                    "{what}"
                );
                let mut uses: Vec<u64> = get(&ex, id).params()[1].as_list().unwrap()[1..]
                    .iter()
                    .map(|b| get(&ex, rid(&get(&ex, rid(b)).params()[1])))
                    .flat_map(|l| l.params()[1].as_list().unwrap())
                    .map(|oe| rid(&get(&ex, rid(oe)).params()[3]))
                    .collect();
                let n = uses.len();
                uses.sort_unstable();
                uses.dedup();
                assert_eq!(uses.len(), n, "{what}: an edge twice");
            } else {
                assert_eq!(boundaries(&ex)[0], 0, "{what}");
                assert!(seam.iter().all(has), "{what}: the seam is not there");
            }
        }
        assert!(
            without > 0,
            "{name}: no placement has a hole across the seam and none on a pole"
        );
    }
}

/// A ball in a ball, a bore through the shell across the seams of both: each sphere has its own
/// pole and rim, the inner one's face turned to the hollow.
#[test]
fn a_hollow_ball_bored_across_its_seams_has_a_pole_on_each_sphere() {
    let (big, small, r) = (12.5, 10.0, 3.0);
    let hollow = less(&ball(&at([0.0; 3]), big), &ball(&at([0.0; 3]), small));
    let bore = Cut::Bore {
        way: X,
        r,
        floor: 0.0,
    };
    let body = less(&hollow, &bore.tool(big));
    // The bore's part inside the hollow takes nothing: its wall there and its floor are not there,
    // and neither is the inner sphere over it.
    let ((v0, a0), (v1, a1)) = (bore.takes(big), bore.takes(small));
    let inner_cap = TAU * small * (small - (small * small - r * r).sqrt());
    let volume = 4.0 / 3.0 * PI * (big * big * big - small * small * small) - (v0 - v1);
    let area = 4.0 * PI * (big * big + small * small) - (a0 - a1) - 2.0 * inner_cap;
    let w = written(&body, "Shell");
    let (ex, _) = reads_as(&w.into_parts().0.text, 3, volume, area, "hollow ball");
    // Two spheres with a pole and a rim each, and the wall.
    assert_eq!(boundaries(&ex)[0], 2);
    assert_eq!(boundaries(&ex)[3], 1);
}

/// Wherever a bound starts, in the file and on the body: a file with the seam in it, each of its
/// loops started at each of its edges, is read and written again without it, and that file is read
/// from each start of its rims.
#[test]
fn a_balls_bounds_say_the_same_from_every_start() {
    let (x, z) = (X, [0.0, 0.0, 1.0]);
    let cases = [
        vec![Cut::bore(x, 3.0)],
        vec![
            Cut::bore(unit([1.0, 0.0, 1.0]), 2.0),
            Cut::bore(unit([1.0, 0.1, -1.0]), 2.0),
        ],
        vec![
            Cut::bore(x, 2.0),
            Cut::bore(unit([1.0, 0.0, 1.0]), 2.0),
            Cut::Flat {
                way: unit([1.0, 0.1, -1.2]),
                at: 10.0,
            },
        ],
    ];
    for cuts in cases {
        let (body, volume, area) = cut_ball(z, x, 10.5, &cuts);
        let faces = body.faces().count();
        let (seam, _) = seams(&body, z);
        assert_eq!(seam.len(), cuts.len() + 1, "one piece more than holes");
        // A datum on a piece of the seam has the file keep it.
        let kept = with_datum(&body, Item::Edge(seam[0])).into_parts().0;
        let long = longest(&kept.exchange);
        assert!(
            long >= 2 * seam.len() + 2 * cuts.len(),
            "the loop runs through the holes"
        );
        for k in 0..long {
            let what = format!("{} holes, started {k} on", cuts.len());
            let (ex, again) = reads_as(&started(&kept.text, k), faces, volume, area, &what);
            assert_eq!(boundaries(&ex)[0], 0, "{what}");
            let text = written(&again, "Ball").into_parts().0.text;
            let (ex, _) = reads_as(&text, faces, volume, area, &what);
            assert_eq!(boundaries(&ex)[0], 1, "{what}");
            if k == 0 {
                for k in 1..longest(&ex) {
                    let what = format!("{} holes, rims started {k} on", cuts.len());
                    reads_as(&started(&text, k), faces, volume, area, &what);
                }
            }
        }
    }
}

/// What the file refers to has to be in it: PMI on any piece of the seam or on a pole keeps the
/// seam as the body has it, PMI on a rim or on one of its vertices does not.
#[test]
fn pmi_on_a_piece_of_a_bored_balls_seam_has_the_seam_written() {
    let z = [0.0, 0.0, 1.0];
    let (body, volume, area) = cut_ball(z, X, 10.5, &[Cut::bore(X, 3.0)]);
    let (seam, poles) = seams(&body, z);
    assert_eq!((seam.len(), poles.len()), (2, 2));
    let rims: Vec<_> = body
        .edges()
        .filter(|e| {
            e.fins()
                .any(|n| matches!(body.face(n.face).unwrap().surface(), Surface::Sphere(_)))
        })
        .filter(|e| !seam.contains(&e.id()) && e.ends()[0] != e.ends()[1])
        .collect();
    assert!(!rims.is_empty());
    let needs = seam.iter().map(|&e| Item::Edge(e));
    let needs = needs.chain(poles.iter().map(|&v| Item::Vertex(v)));
    let not = rims
        .iter()
        .flat_map(|e| [Item::Edge(e.id()), Item::Vertex(e.ends()[0])]);
    let all = needs.map(|i| (i, 0)).chain(not.map(|i| (i, 1)));
    for (item, want) in all {
        let what = format!("{item:?}");
        let text = with_datum(&body, item).into_parts().0.text;
        let (ex, _) = reads_as(&text, 3, volume, area, &what);
        assert_eq!(boundaries(&ex)[0], want, "{what}");
    }
}

/// Flats all round the equator, a gap between each two. The point at the pole says which side of
/// the rims the ball is on however narrow the gaps are, but a reader has to find a way through one
/// for its own seam: where a hundred times the resolution, taken off both sides, closes them all, the
/// file has it.
#[test]
fn a_ball_with_holes_nearly_touching_has_a_way_between_them() {
    let (z, r) = ([0.0, 0.0, 1.0], 10.0);
    let zone = doc().resolution().zone().mm();
    for (n, gap, want) in [
        (3, 1.0, 1),
        (3, 1000.0 * zone, 1),
        (6, 1000.0 * zone, 1),
        (3, 10.0 * zone, 0),
        (3, 2.0 * zone, 0),
    ] {
        let half = PI / f64::from(n) - 0.5 * gap / r;
        let flats: Vec<Cut> = (0..n)
            .map(|i| {
                let turn = 0.4 + TAU * f64::from(i) / f64::from(n);
                Cut::Flat {
                    way: [fmath::cos(turn), fmath::sin(turn), 0.0],
                    at: r * fmath::cos(half),
                }
            })
            .collect();
        let what = format!("{n} flats, {gap} mm apart");
        let (body, volume, area) = cut_ball(z, X, r, &flats);
        let text = written(&body, "Ball").into_parts().0.text;
        let (ex, _) = reads_as(&text, flats.len() + 1, volume, area, &what);
        assert_eq!(boundaries(&ex)[0], want, "{what}");
    }
}

/// Two flats one above the other, each rim with its vertices where it crosses the seam. Where the
/// nearest two of those are within a hundred times the resolution, a coarser reader makes one of
/// them, though no edge that is written joins them and every edge at them is long: the file has the
/// seam. Just past that it has not; nor where the rims are as near, but beside the seam, and their
/// vertices are not.
#[test]
fn rims_with_vertices_nearly_touching_have_the_seam_written() {
    let (z, r, half) = ([0.0, 0.0, 1.0], 10.0, 0.4_f64);
    let zone = doc().resolution().zone().mm();
    for (gaps, turn, want) in [(90.0, 0.0, 0), (110.0, 0.0, 1), (90.0, 0.2, 1)] {
        let up = half + 0.5 * gaps * zone / r;
        let flats = [up, -up].map(|up| {
            let out = fmath::cos(up);
            Cut::Flat {
                way: [
                    out * fmath::cos(turn),
                    out * fmath::sin(turn),
                    fmath::sin(up),
                ],
                at: r * fmath::cos(half),
            }
        });
        let what = format!("rims {gaps} resolutions apart, {turn} from the seam");
        let (body, volume, area) = cut_ball(z, X, r, &flats);
        let text = written(&body, "Ball").into_parts().0.text;
        let (ex, _) = reads_as(&text, 3, volume, area, &what);
        assert_eq!(boundaries(&ex)[0], want, "{what}");
    }
}

/// A flat whose rim passes a pole. Through the pole, the pole is on no side of the rim; just beside
/// it, the rim may run more than a quarter turn round the pole between two of the points a reader
/// follows it by, and be taken for one that runs round it. Both have the seam written, and so has a
/// flat over the pole. The seam stays out with the pole well clear of the rim, and where the rim
/// crosses the seam, and so has a vertex, just where it is nearest to the pole.
#[test]
fn a_rim_beside_a_pole_has_the_seam_written() {
    let (z, r, wide) = ([0.0, 0.0, 1.0], 10.0, 0.3_f64);
    // `off` is how far the pole is outside the rim, in mm along the ball, and `turn` how far the
    // flat is turned from the seam.
    for (off, turn, want) in [
        (0.0, 0.6, 0),
        (1e-3, 0.6, 0),
        (0.1, 0.6, 0),
        (-1e-3, 0.6, 0),
        (-1.0, 0.6, 0),
        (1.0, 0.6, 1),
        (0.0, 0.0, 0),
        (1e-3, 0.0, 0),
        (1e-2, 0.0, 1),
    ] {
        let tilt = wide + off / r;
        let way = [
            fmath::sin(tilt) * fmath::cos(turn),
            fmath::sin(tilt) * fmath::sin(turn),
            fmath::cos(tilt),
        ];
        let what = format!("pole {off} mm outside the rim, {turn} from the seam");
        let (body, volume, area) = cut_ball(
            z,
            X,
            r,
            &[Cut::Flat {
                way,
                at: r * fmath::cos(wide),
            }],
        );
        let text = written(&body, "Ball").into_parts().0.text;
        let (ex, _) = reads_as(&text, 2, volume, area, &what);
        assert_eq!(boundaries(&ex)[0], want, "{what}");
    }
}

/// The bored ball's sphere alone, a sheet: nothing beside it says on which side of the rims it
/// lies, and the point at its pole does.
#[test]
fn a_sheet_of_a_bored_ball_is_written_with_a_pole_and_its_rims() {
    let r = 10.5;
    let (z, bore) = ([0.0, 0.0, 1.0], 3.0);
    let (body, ..) = cut_ball(z, X, r, &[Cut::bore(X, bore)]);
    // The solid's file, its seam kept by a datum, with a sheet of its sphere in place of its shell.
    let w = with_datum(&body, Item::Edge(seams(&body, z).0[0]));
    let sphere = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let id = w.faces[0][0].iter().find(|f| f.0 == sphere).unwrap().1;
    let sheet: String = w
        .into_parts()
        .0
        .text
        .split_inclusive('\n')
        .map(|line| {
            if let Some((at, _)) = line.split_once("=CLOSED_SHELL(") {
                return format!("{at}=OPEN_SHELL('',(#{id}));\n");
            }
            if let Some((at, of)) = line.split_once("=MANIFOLD_SOLID_BREP('Ball',") {
                let of = of.trim_end().trim_end_matches(");");
                return format!("{at}=SHELL_BASED_SURFACE_MODEL('Ball',({of}));\n");
            }
            line.replace(
                "ADVANCED_BREP_SHAPE_REPRESENTATION",
                "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            )
        })
        .collect();
    let imp = run(|cx| {
        import(
            &parse(&sheet).unwrap().exchange,
            &ReadOptions::default(),
            cx,
        )
    });
    let imp = imp.unwrap();
    assert_eq!(imp.built.len(), 1, "{:?}", imp.unbuilt);
    let sheet = &imp.built[0].body;
    let area = TAU * r * (r + (r * r - bore * bore).sqrt());
    let (ex, imp) = read_back(&written(sheet, "Sheet").into_parts().0.text);
    assert_eq!(boundaries(&ex)[0], 1);
    assert_eq!(imp.built.len(), 1, "{:?}", imp.unbuilt);
    assert_eq!(imp.built[0].kind, scx_step::SolidOrSheet::Sheet);
    let built = &imp.built[0].body;
    assert_eq!(built.faces().count(), 1);
    close(measure(built).1, area, 1e-7);
}

/// `body` with the vertex `v` moved by `by`, its accuracy recorded as twice that.
fn with_vertex_off(body: &Brep, v: VertexId, by: V) -> Brep {
    let mut d = body.edit();
    let off = mm(2.0 * dot(by, by).sqrt());
    let vertex = d.vertex_mut(v).unwrap();
    vertex.point += Vec3::new(by[0], by[1], by[2]);
    vertex.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(off).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::EndsAtVertex(EdgeEnd::Start),
            bound: off,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    }));
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

/// A pole whose vertex is off it by more than the file's uncertainty, though within its own
/// accuracy: a reader takes a point for the pole by the uncertainty alone, and left a ball with
/// that vertex's point unbuilt. The pole itself is written then, for a bored ball and a whole one,
/// the vertex off along the axis and beside it. A vertex the uncertainty has at the pole keeps its
/// own point, as every one does in a file that states the loosest accuracy.
#[test]
fn a_pole_off_by_more_than_the_file_says_is_written_where_the_sphere_has_it() {
    let (z, r) = ([0.0, 0.0, 1.0], 10.0);
    let zone = doc().resolution().zone().mm();
    let as_loose = WriteOptions::default().stating(ContextUncertainty::Loosest);
    for (name, cuts, faces) in [("whole", vec![], 1), ("bored", vec![Cut::bore(X, 3.0)], 3)] {
        let (body, volume, area) = cut_ball(z, X, r, &cuts);
        let (_, poles) = seams(&body, z);
        for (pole, way, off) in poles
            .into_iter()
            .flat_map(|p| [X, [0.0, 1.0, 0.0], z].map(|way| (p, way)))
            .flat_map(|(p, way)| [-10.0, -1.2, 0.5, 1.2, 10.0].map(|n| (p, way, n * zone)))
        {
            let upper = body.vertex(pole).unwrap().point().z > 0.0;
            let what = format!("{name}, upper pole {upper}, off by {off} along {way:?}");
            let ball = with_vertex_off(&body, pole, way.map(|c| c * off));
            for opts in [&WriteOptions::default(), &as_loose] {
                let w = run(|cx| write_bodies("part", &[Body::new("Ball", &ball)], opts, cx));
                let w = w.unwrap();
                let stated = w.uncertainty;
                let (ex, _) = reads_as(&w.into_parts().0.text, faces, volume, area, &what);
                assert_eq!(boundaries(&ex)[0], 1, "{what}");
                let (_, bound) = ex
                    .instances()
                    .find(|(_, e)| e.name() == "VERTEX_LOOP")
                    .unwrap();
                let at = vertex(&ex, rid(&bound.params()[1]));
                // The lower pole is not in the file.
                let own = upper && off.abs() <= stated;
                let from_pole = sub(at, [0.0, 0.0, r]);
                let gap = sub(from_pole, way.map(|c| if own { c * off } else { 0.0 }));
                assert!(dot(gap, gap).sqrt() < 1e-12, "{what}: {at:?}");
            }
        }
    }
}
