// Written for solidcorex. Apache-2.0.
//! The drawn PMI a file is written with (`WriteOptions::drawn`): written and read back by
//! `scx_step::callouts` and `scx_step::views`, checked in the file's own graph, refused piece by
//! piece, and the drawings of the NIST files written once more.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::protocol::Ap242Edition;
use scx_step::callouts::{
    self, Arc, Drawing, Extent, LeaderEnd, LinkTo, Look, Role, Shows, Stroke, Symbol, Triangles,
};
use scx_step::ids::Version;
use scx_step::pmi::{self, General, Note, NoteOn, Record};
use scx_step::views::{self, Camera, Projection, Section, Setup, View as ViewRead, Window, counts};
use scx_step::write::drawn::{
    About, Callout, DrawnCause, Leader, LeaderTo, Piece, Placeholder, Plane, View,
};
use scx_step::write::{
    Drawn, Element, FileNames, Identifier, Ids, Mesh, MeshFace, Need, Omitted, Target, plan_files,
    write_files,
};

#[path = "../callouts/files.rs"]
mod files;

use super::edition::plate;
use super::*;

/// [`read_back`] for a file with drawn PMI, which has readers of its own: the import reports
/// that it did not take it, and nothing else.
pub(crate) fn read_drawn(text: &str) -> (Exchange, Import) {
    let ex = parse(text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let mut report = imp.read.report.clone();
    report.warnings.retain(|w| {
        let own = |what: &str| matches!(what, "drawn annotations" | "saved views");
        !matches!(w, ImportWarning::Unused { what, .. } if own(what))
    });
    assert_all_used(&report);
    (ex, imp)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn drawing(presents: &str, paths: Vec<Vec<Stroke>>) -> Drawing {
    Drawing {
        entity: 0,
        presents: presents.into(),
        paths,
        filled: false,
        triangles: Triangles::default(),
        look: Look::default(),
    }
}

fn line(points: &[Point3]) -> Stroke {
    Stroke::Line(points.to_vec())
}

/// A callout of one line on the first plane.
fn plain(name: &str, presents: &str, about: Vec<About>) -> Callout {
    Callout {
        name: name.into(),
        plane: 0,
        drawings: vec![drawing(
            presents,
            vec![vec![line(&[p(0.0, 0.0, 20.0), p(10.0, 0.0, 20.0)])]],
        )],
        placeholder: None,
        about,
        related: vec![],
    }
}

/// A camera that looks down on the plate from 100 mm.
fn camera() -> Camera {
    Camera {
        at: frame([40.0, 20.0, 110.0], [0.0, 0.0, -1.0], [-1.0, 0.0, 0.0]),
        setup: Setup::Practice,
        projection: Projection::Parallel,
        point: Point3::ORIGIN,
        distance: 100.0,
        window: Window {
            corner: [-60.0, -45.0],
            size: [120.0, 90.0],
        },
        front: None,
        back: None,
        sides: false,
    }
}

fn view(name: &str, callouts: Vec<usize>) -> View {
    View {
        name: name.into(),
        default: false,
        callouts,
        at: camera(),
        section: None,
    }
}

/// The plate of the edition tests with drawn PMI of every form: a drawing of a line, an arc and
/// a composite curve; a filled one; a tessellated one; a placeholder with each leader line; links
/// to a record of each kind, to items and to the part; and views with and without a section.
pub(crate) fn everything() -> (Brep, Pmi<On>, Drawn) {
    let (b, pmi) = plate();
    let top = on(0, Item::Face(plane(&b, 2, 10.0)));
    let side = on(0, Item::Face(plane(&b, 0, 0.0)));
    let edge = on(0, Item::Edge(b.edges().next().unwrap().id()));
    let arc = |start: f64, sweep: f64| {
        Stroke::Arc(Arc {
            at: at([5.0, 5.0, 20.0]),
            radius: 5.0,
            start,
            sweep,
        })
    };
    let mut position = drawing(
        "position",
        vec![
            vec![line(&[
                p(0.0, 0.0, 20.0),
                p(10.0, 0.0, 20.0),
                p(10.0, 4.0, 20.0),
            ])],
            vec![arc(0.0, TAU)],
            vec![arc(1.0, 4.0)],
            vec![line(&[p(0.0, 5.0, 20.0), p(10.0, 5.0, 20.0)]), arc(0.0, PI)],
        ],
    );
    position.look = Look {
        colour: Some([1.0, 0.5, 0.0]),
        width: Some(0.25),
        font: Some("dashed".into()),
    };
    let mut filled = drawing(
        "position",
        vec![vec![line(&[
            p(0.0, 0.0, 20.0),
            p(2.0, 0.0, 20.0),
            p(0.0, 2.0, 20.0),
            p(0.0, 0.0, 20.0),
        ])]],
    );
    filled.filled = true;
    filled.look.colour = Some([0.0, 0.0, 1.0]);
    let mut mesh = drawing(
        "flatness",
        vec![vec![
            line(&[p(0.0, 0.0, 30.0), p(3.0, 0.0, 30.0)]),
            line(&[p(3.0, 0.0, 30.0), p(3.0, 4.0, 30.0)]),
        ]],
    );
    mesh.triangles = Triangles {
        points: vec![
            p(0.0, 0.0, 30.0),
            p(3.0, 0.0, 30.0),
            p(0.0, 4.0, 30.0),
            p(3.0, 4.0, 30.0),
        ],
        triangles: vec![[0, 1, 2], [2, 1, 3]],
    };
    mesh.look.colour = Some([0.25, 0.25, 0.25]);
    let placeholder = Placeholder {
        presents: "position".into(),
        role: Role::Gps,
        at: at([0.0, 2.0, 20.0]),
        extent: Some(Extent {
            at: at([0.0, 0.0, 20.0]),
            size: [10.0, 4.0],
        }),
        line_spacing: 7.0,
        leaders: vec![
            Leader {
                to: LeaderTo::Face(top.clone()),
                points: vec![
                    (p(0.0, 0.0, 20.0), Symbol::None),
                    (p(0.0, 0.0, 10.0), Symbol::Arrow),
                ],
            },
            Leader {
                to: LeaderTo::Annotation,
                points: vec![
                    (p(0.0, 0.0, 20.0), Symbol::Dot),
                    (p(5.0, 0.0, 20.0), Symbol::Triangle),
                ],
            },
            Leader {
                to: LeaderTo::Beside(0, side.clone()),
                points: vec![
                    (p(-9.0, 0.0, 5.0), Symbol::Circle),
                    (p(0.0, 0.0, 5.0), Symbol::Arrow),
                ],
            },
        ],
    };
    let callouts = vec![
        Callout {
            name: "Position.1".into(),
            plane: 0,
            drawings: vec![position, filled],
            placeholder: Some(placeholder),
            about: vec![
                About::Record(Record::Tolerance(0)),
                About::Record(Record::Datum(0)),
                About::Items(vec![top, side, edge]),
            ],
            related: vec![2, 0],
        },
        Callout {
            name: "Flatness.1".into(),
            plane: 1,
            drawings: vec![mesh],
            placeholder: None,
            about: vec![About::Record(Record::Tolerance(1))],
            related: vec![],
        },
        plain(
            "Datum A",
            "datum",
            vec![
                About::Record(Record::Datum(0)),
                About::Record(Record::Datum(0)),
            ],
        ),
        plain(
            "Width",
            "linear dimension",
            vec![About::Record(Record::Dimension(2))],
        ),
        plain(
            "Bore",
            "diameter dimension",
            vec![About::Record(Record::Dimension(0))],
        ),
        plain(
            "Target",
            "datum target",
            vec![About::Record(Record::Target(1))],
        ),
        plain("Note", "note", vec![About::Part]),
    ];
    let planes = vec![
        Plane {
            name: "Top".into(),
            at: at([0.0, 0.0, 20.0]),
            size: None,
        },
        Plane {
            name: "Above".into(),
            at: at([0.0, 0.0, 30.0]),
            size: Some([80.0, 40.0]),
        },
        Plane {
            name: "Empty".into(),
            at: at([0.0, 0.0, 40.0]),
            size: None,
        },
    ];
    let mut cut = view("Section A-A", vec![1, 0]);
    cut.default = true;
    cut.section = Some(Section::Plane(frame(
        [40.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let drawn = Drawn {
        part: 0,
        planes,
        callouts,
        views: vec![view("All", (0..7).collect()), cut],
    };
    (b, pmi, drawn)
}

fn third() -> WriteOptions {
    WriteOptions::default().in_edition(Ap242Edition::Third)
}

fn put(b: &Brep, pmi: Pmi<On>, opts: &WriteOptions) -> Result<Written, WriteError> {
    let part = Part {
        name: "Plate",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Plate", b)],
        children: vec![],
        pmi,
        ..Part::default()
    };
    run(|cx| write(&[part], 0, opts, cx))
}

pub(crate) fn back(ex: &Exchange) -> (callouts::Read, views::Views) {
    let opts = ReadOptions::default();
    let drawn = callouts::read(ex, &opts);
    let v = views::read(ex, &opts, &drawn);
    assert!(drawn.skipped.is_empty(), "{:?}", drawn.skipped);
    assert!(v.skipped.is_empty(), "{:?}", v.skipped);
    let bad = counts::check(&counts::stated(ex, &opts).stated, &drawn, &v);
    assert!(bad.is_empty(), "{bad:?}");
    (drawn, v)
}

/// The same strokes, to the last places of an angle.
fn same(a: &[Vec<Stroke>], b: &[Vec<Stroke>]) {
    assert_eq!(a.len(), b.len());
    for (a, b) in a.iter().zip(b) {
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            match (a, b) {
                (Stroke::Line(a), Stroke::Line(b)) => assert_eq!(a, b),
                (Stroke::Arc(a), Stroke::Arc(b)) => {
                    assert_eq!((a.at, a.radius, a.start), (b.at, b.radius, b.start));
                    assert!((a.sweep - b.sweep).abs() < 1e-14 * TAU, "{a:?} {b:?}");
                }
                _ => panic!("{a:?} {b:?}"),
            }
        }
    }
}

/// Everything written reads back as given, on the entities the write says, and the file still
/// imports as the plate with its PMI and no mesh.
#[test]
fn drawn_pmi_reads_back_as_written() {
    let (b, pmi, given) = everything();
    let w = put(&b, pmi.clone(), &third().drawing(given.clone())).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let faces = w.faces[0][0].clone();
    let (ex, imp) = read_drawn(&w.clone().into_parts().0.text);
    assert_eq!(imp.built.len(), 1);
    assert!(imp.meshes.is_empty(), "{:?}", imp.meshes);
    let (read, v) = back(&ex);
    assert_eq!(read.callouts.len(), 7);
    let face = |on: On| match on.item {
        Item::Face(f) => faces.iter().find(|x| x.0 == f).unwrap().1,
        _ => panic!(),
    };
    let id = |name: &str| read.callouts.iter().find(|c| c.name == name).unwrap();
    for c in &given.callouts {
        let got = id(&c.name);
        assert!(got.shape.is_some() && !got.hidden);
        assert_eq!(got.drawings.len(), c.drawings.len());
        for (g, d) in got.drawings.iter().zip(&c.drawings) {
            assert_eq!(
                (&g.presents, g.filled, &g.triangles),
                (&d.presents, d.filled, &d.triangles)
            );
            assert_eq!((g.look.colour, g.look.width), (d.look.colour, d.look.width));
            if d.triangles.triangles.is_empty() {
                same(&g.paths, &d.paths);
            } else {
                // The strokes of a path are one strip.
                assert_eq!(
                    g.paths,
                    [[line(&[
                        p(0.0, 0.0, 30.0),
                        p(3.0, 0.0, 30.0),
                        p(3.0, 4.0, 30.0)
                    ])]]
                );
            }
        }
    }
    assert_eq!(
        id("Position.1").drawings[0].look.font.as_deref(),
        Some("dashed")
    );
    // The planes, their sizes and what is on them.
    let planes: Vec<_> = read
        .planes
        .iter()
        .map(|p| (p.name.as_str(), p.at, p.size, p.callouts.len()))
        .collect();
    let want: Vec<_> = given
        .planes
        .iter()
        .zip([6, 1, 0])
        .map(|(p, n)| (p.name.as_str(), p.at, p.size, n))
        .collect();
    assert_eq!(planes, want);
    // The placeholder.
    let first = id("Position.1");
    let (got, was) = (
        &first.placeholders[0],
        given.callouts[0].placeholder.as_ref().unwrap(),
    );
    assert_eq!(
        (got.at, got.extent, got.line_spacing, got.role),
        (was.at, was.extent, Some(7.0), was.role)
    );
    let ends: Vec<_> = got
        .leaders
        .iter()
        .map(|l| {
            (
                l.end,
                l.points
                    .iter()
                    .map(|p| (p.at, p.symbol))
                    .collect::<Vec<_>>(),
                l.points[1].face,
            )
        })
        .collect();
    let (LeaderTo::Face(top), LeaderTo::Beside(_, side)) =
        (was.leaders[0].to.clone(), was.leaders[2].to.clone())
    else {
        panic!()
    };
    assert_eq!(
        ends[0],
        (
            LeaderEnd::Model,
            was.leaders[0].points.clone(),
            Some(face(top))
        )
    );
    assert_eq!(
        ends[1],
        (LeaderEnd::Annotation, was.leaders[1].points.clone(), None)
    );
    assert_eq!(
        ends[2],
        (
            LeaderEnd::Auxiliary(got.leaders[0].entity),
            was.leaders[2].points.clone(),
            Some(face(side))
        )
    );
    // The links, by what their definitions are in the file.
    let links = |name: &str| -> Vec<(LinkTo, String, bool)> {
        id(name)
            .links
            .iter()
            .map(|l| {
                let e = ex.get(l.definition).unwrap();
                let kind = e
                    .records()
                    .iter()
                    .map(|r| r.name.as_str())
                    .find(|n| {
                        n.ends_with("_TOLERANCE")
                            && !n.starts_with("GEOMETRIC")
                            && !n.starts_with("MODIFIED")
                    })
                    .unwrap_or_else(|| e.name());
                (l.to, kind.to_owned(), l.placeholder.is_some())
            })
            .collect()
    };
    let one = |to, kind: &str, placed| (to, kind.to_owned(), placed);
    assert_eq!(
        links("Position.1"),
        [
            one(LinkTo::Tolerance, "POSITION_TOLERANCE", true),
            one(LinkTo::Datum, "DATUM_FEATURE", false),
            one(LinkTo::Geometry, "SHAPE_ASPECT", false),
        ]
    );
    assert_eq!(
        links("Flatness.1"),
        [one(LinkTo::Tolerance, "FLATNESS_TOLERANCE", false)]
    );
    // Given twice, linked once.
    assert_eq!(
        links("Datum A"),
        [one(LinkTo::Datum, "DATUM_FEATURE", false)]
    );
    assert_eq!(
        links("Width"),
        [one(LinkTo::Dimension, "DIMENSIONAL_LOCATION", false)]
    );
    assert_eq!(
        links("Bore"),
        [one(
            LinkTo::Dimension,
            "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
            false
        )]
    );
    assert_eq!(
        links("Target"),
        [one(
            LinkTo::DatumTarget,
            "PLACED_DATUM_TARGET_FEATURE",
            false
        )]
    );
    assert_eq!(
        links("Note"),
        [one(LinkTo::Part, "PRODUCT_DEFINITION_SHAPE", false)]
    );
    assert_eq!(read.aspects[&first.links[2].definition].len(), 3);
    assert_eq!(first.related, [id("Datum A").entity]);
    // The views.
    let got: Vec<_> = v
        .views
        .iter()
        .map(|x| {
            (
                x.name.as_str(),
                x.default,
                x.at,
                x.section.clone(),
                v.model(x.model).unwrap().callouts.len(),
            )
        })
        .collect();
    let want: Vec<_> = given
        .views
        .iter()
        .map(|x| {
            (
                x.name.as_str(),
                x.default,
                x.at,
                x.section.clone(),
                x.callouts.len(),
            )
        })
        .collect();
    assert_eq!(got, want);
    let global: Vec<_> = v.models.iter().filter(|m| m.global).collect();
    assert_eq!(
        (
            global.len(),
            global[0].callouts.len(),
            global[0].representations.len()
        ),
        (1, 7, 1)
    );
}

/// The records the callouts of `read` are about, by their links, of the one part of the file:
/// each once.
fn records(
    read: &callouts::Read,
    by_entity: &BTreeMap<u64, (usize, Record)>,
) -> Vec<(String, Vec<Record>)> {
    let of = |c: &callouts::Callout| {
        let links = c.links.iter().filter_map(|l| by_entity.get(&l.definition));
        let mut out: Vec<Record> = Vec::new();
        for &(part, record) in links {
            assert_eq!(part, 0);
            if !out.contains(&record) {
                out.push(record);
            }
        }
        (c.name.clone(), out)
    };
    read.callouts.iter().map(of).collect()
}

/// A record by its letters or its value, whatever its place.
fn says<I>(pmi: &Pmi<I>, record: Record) -> String {
    match record {
        Record::Datum(k) => pmi.datums[k].letters.clone(),
        Record::Dimension(k) => format!("{:?}", pmi.dimensions[k].value),
        Record::Tolerance(k) => {
            let t = &pmi.tolerances[k];
            format!("{:?} {}", t.kind, t.value_mm)
        }
        Record::Target(k) => format!("{}{}", pmi.targets[k].datum, pmi.targets[k].id),
        Record::Note(k) => pmi.notes[k].lines[0].text.clone(),
        Record::General(k) => pmi.general[k].class.clone(),
        _ => panic!("no overall or unspecified tolerance is given: {record:?}"),
    }
}

/// A callout's links find its records in `pmi::read` of the written file, the same records it was
/// written with; and carried onto the imported bodies they write once more, about the same.
#[test]
fn callouts_keep_their_records_from_file_to_file() {
    let (b, pmi, given) = everything();
    let w = put(&b, pmi, &third().drawing(given.clone())).unwrap();
    let (ex, imp) = read_drawn(&w.into_parts().0.text);
    let (read, _) = back(&ex);
    let semantic = pmi::read(&ex);
    let first = records(&read, &semantic.records());
    let part = &semantic.parts[0].pmi;
    let (_, original, _) = everything();
    let texts: Vec<Vec<String>> = first
        .iter()
        .map(|(_, found)| found.iter().map(|r| says(part, *r)).collect())
        .collect();
    for ((c, (name, _)), found) in given.callouts.iter().zip(&first).zip(&texts) {
        let mut want: Vec<String> = Vec::new();
        for a in &c.about {
            if let About::Record(r) = a
                && !want.contains(&says(&original, *r))
            {
                want.push(says(&original, *r));
            }
        }
        assert_eq!(&c.name, name);
        assert_eq!(found, &want, "{name}");
    }
    // Once more, from what was read.
    let carried = on_bodies(&semantic, &imp.built).parts.remove(0);
    // On the bodies the records have places of their own, and still their ids.
    let ids = carried.ids.records();
    let on_them = |c: &callouts::Callout| -> Vec<About> {
        let found: Vec<Record> = c
            .links
            .iter()
            .filter_map(|l| ids.get(&l.definition).copied())
            .collect();
        found.into_iter().map(About::Record).collect()
    };
    let callouts = read.callouts.iter().map(|c| Callout {
        name: c.name.clone(),
        plane: read
            .planes
            .iter()
            .position(|p| Some(&p.entity) == c.planes.first())
            .unwrap(),
        drawings: c.drawings.clone(),
        placeholder: None,
        about: on_them(c),
        related: vec![],
    });
    let again = Drawn {
        callouts: callouts.collect(),
        views: vec![],
        ..given
    };
    let w = put(&imp.built[0].body, carried.pmi, &third().drawing(again)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = w.into_parts().0.exchange;
    let (read, _) = back(&ex);
    let semantic = pmi::read(&ex);
    let part = &semantic.parts[0].pmi;
    for ((name, now), was) in records(&read, &semantic.records()).iter().zip(&texts) {
        let now: Vec<String> = now.iter().map(|r| says(part, *r)).collect();
        assert_eq!(&now, was, "{name}");
    }
}

/// The issue's square (#426): 10 mm across, drawn as a callout about a hole and shown in two
/// views, reads back with its four corners, the hole's face and both views.
#[test]
fn a_square_about_a_hole_in_two_views_reads_back() {
    let b = block_less_cylinder([80.0, 40.0, 10.0], [40.0, 15.0, -1.0], 6.0, 12.0);
    let hole = cylinders(&b)[0].1;
    let corners = [
        p(35.0, 10.0, 20.0),
        p(45.0, 10.0, 20.0),
        p(45.0, 20.0, 20.0),
        p(35.0, 20.0, 20.0),
    ];
    let mut round = corners.to_vec();
    round.push(corners[0]);
    let mut c = plain(
        "Square",
        "note",
        vec![About::Items(vec![on(0, Item::Face(hole))])],
    );
    c.drawings = vec![drawing("note", vec![vec![line(&round)]])];
    let drawn = Drawn {
        part: 0,
        planes: vec![Plane {
            name: "Top".into(),
            at: at([0.0, 0.0, 20.0]),
            size: None,
        }],
        callouts: vec![c],
        views: vec![view("One", vec![0]), view("Two", vec![0])],
    };
    let w = put(&b, Pmi::default(), &WriteOptions::default().drawing(drawn)).unwrap();
    let faces = w.faces[0][0].clone();
    let (ex, _) = read_drawn(&w.into_parts().0.text);
    let (read, v) = back(&ex);
    let [c] = &read.callouts[..] else {
        panic!("{:?}", read.callouts)
    };
    assert_eq!(c.drawings[0].paths, [[line(&round)]]);
    let [link] = c.links[..] else {
        panic!("{:?}", c.links)
    };
    let hole: Vec<_> = faces
        .iter()
        .filter(|f| f.0 == hole)
        .map(|f| FileItem::Face(f.1))
        .collect();
    assert_eq!(
        (link.to, &read.aspects[&link.definition]),
        (LinkTo::Geometry, &hole)
    );
    let shown: Vec<_> = v
        .views
        .iter()
        .map(|x| (x.name.as_str(), &v.model(x.model).unwrap().callouts[..]))
        .collect();
    assert_eq!(shown, [("One", &[c.entity][..]), ("Two", &[c.entity][..])]);
}

/// A section written on a box keeps the half its normal points to in the file read back.
#[test]
fn a_written_section_leaves_the_side_given() {
    let b = block([0.0; 3], [10.0, 20.0, 30.0]);
    for z in [1.0, -1.0] {
        let mut v = view("cut", vec![]);
        v.section = Some(Section::Plane(frame(
            [4.0, 0.0, 0.0],
            [z, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        )));
        let drawn = Drawn {
            views: vec![v],
            ..Drawn::default()
        };
        let w = put(&b, Pmi::default(), &WriteOptions::default().drawing(drawn)).unwrap();
        let (ex, imp) = read_drawn(&w.into_parts().0.text);
        let (_, v) = back(&ex);
        let halves = [
            ([-1.0, -1.0, -1.0], [5.0, 22.0, 32.0]),
            ([4.0, -1.0, -1.0], [7.0, 22.0, 32.0]),
        ]
        .map(|(o, size)| {
            run(|cx| {
                boolean(
                    &imp.built[0].body,
                    &block(o, size),
                    BooleanOp::Intersect,
                    cx,
                )
            })
            .unwrap()
            .body
        });
        let kept: Vec<f64> = halves
            .iter()
            .map(measure)
            .filter(|(vol, _, m)| v.views[0].keeps(p(m[0] / vol, m[1] / vol, m[2] / vol)))
            .map(|m| m.0)
            .collect();
        assert_eq!(kept.len(), 1);
        close(kept[0], if z > 0.0 { 3600.0 } else { 2400.0 }, 1e-9);
    }
}

/// Nested unions and intersections come out as the file may have them (two elements or more, a
/// union only of planes and intersections, and the other way round) and keep the same points.
#[test]
fn a_nested_section_keeps_the_same_points() {
    let on = |z: V, o: V| Section::Plane(frame(o, z, [z[1], z[2], z[0]]));
    let [x, y, z] = [
        on([1.0, 0.0, 0.0], [4.0, 0.0, 0.0]),
        on([0.0, 1.0, 0.0], [0.0, 4.0, 0.0]),
        on([0.0, 0.0, 1.0], [0.0, 0.0, 4.0]),
    ];
    let cases = [
        Section::Union(vec![x.clone()]),
        Section::Union(vec![Section::Union(vec![x.clone(), y.clone()]), z.clone()]),
        Section::Intersection(vec![
            x.clone(),
            Section::Intersection(vec![y.clone(), Section::Union(vec![z.clone(), x.clone()])]),
        ]),
        Section::Union(vec![
            Section::Intersection(vec![x, y]),
            Section::Union(vec![Section::Intersection(vec![z])]),
        ]),
    ];
    let b = block([0.0; 3], [8.0; 3]);
    for s in cases {
        let mut v = view("cut", vec![]);
        v.section = Some(s.clone());
        let drawn = Drawn {
            views: vec![v],
            ..Drawn::default()
        };
        let w = put(&b, Pmi::default(), &WriteOptions::default().drawing(drawn)).unwrap();
        let ex = w.into_parts().0.exchange;
        for (_, e) in ex.instances() {
            let (inner, least) = match e.name() {
                "CAMERA_MODEL_D3_MULTI_CLIPPING" => (3, 1),
                n if n.starts_with("CAMERA_MODEL_D3_MULTI_CLIPPING_") => (1, 2),
                _ => continue,
            };
            let of = e.params()[inner].as_list().unwrap();
            assert!(of.len() >= least, "{e:?}");
            for i in of {
                let i = ex.get(i.as_ref_id().unwrap()).unwrap().name();
                let intersects = e.name() != "CAMERA_MODEL_D3_MULTI_CLIPPING_UNION";
                let other = if intersects {
                    "_UNION"
                } else {
                    "_INTERSECTION"
                };
                assert!(i == "PLANE" || i.ends_with(other), "{} in {}", i, e.name());
            }
        }
        let (_, v) = back(&ex);
        for k in 0..8 {
            let at = [1, 2, 4].map(|bit| if k & bit != 0 { 5.0 } else { 3.0 });
            let at = p(at[0], at[1], at[2]);
            assert_eq!(v.views[0].keeps(at), s.keeps(at), "{s:?} {at:?}");
        }
    }
}

/// What is left out of the drawn PMI, in the order listed.
fn left(omitted: &[(usize, Omitted)]) -> Vec<(Piece, DrawnCause)> {
    let of = |o: &Omitted| match o {
        Omitted::Drawn { piece, cause } => Some((*piece, cause.clone())),
        _ => None,
    };
    omitted.iter().filter_map(|(_, o)| of(o)).collect()
}

/// The file is in the lowest edition that has its pieces, and says which asked for it. In a
/// lower one named for it, they are left out and listed, and the file is the one the rest gives;
/// asked to refuse, it is refused. In the first edition a view has its name on the camera and no
/// `MODEL_GEOMETRIC_VIEW`. A file with no drawn PMI has nothing of all this.
#[test]
fn each_piece_needs_the_edition_it_came_with() {
    use Ap242Edition::{First, Second, Third};
    let (b, pmi, all) = everything();
    let mut unplaced = all.clone();
    unplaced.callouts[0].placeholder = None;
    let mut plain = unplaced.clone();
    plain.views[1].default = false;
    let put =
        |drawn: &Drawn, opts: WriteOptions| put(&b, pmi.clone(), &opts.drawing(drawn.clone()));
    // The validation properties of the records ask for the second edition themselves.
    let auto = || WriteOptions::default().without_validation();
    let needs = |piece, first| Need {
        element: Element::Drawn { part: 0, piece },
        first,
    };
    let placed = needs(Piece::Placeholder(0), Third);
    let default = needs(Piece::DefaultView(1), Second);
    for (drawn, edition, needing) in [
        (&all, Third, vec![placed, default]),
        (&unplaced, Second, vec![default]),
        (&plain, First, vec![]),
    ] {
        let w = put(drawn, auto()).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        assert_eq!((w.edition, w.needing), (edition, needing));
    }
    let gone = |piece, first| (piece, DrawnCause::Edition { first });
    let (no_place, no_default) = (
        gone(Piece::Placeholder(0), Third),
        gone(Piece::DefaultView(1), Second),
    );
    for (edition, same, lost) in [
        (First, &plain, vec![no_place.clone(), no_default]),
        (Second, &unplaced, vec![no_place]),
    ] {
        let w = put(&all, auto().in_edition(edition)).unwrap();
        assert_eq!((w.edition, left(&w.omitted)), (edition, lost.clone()));
        assert_eq!(w.omitted.len(), lost.len());
        let rest = put(same, auto().in_edition(edition)).unwrap();
        assert_eq!(w.needing, rest.needing);
        assert_eq!(w.into_parts().0.text, rest.into_parts().0.text);
        let (piece, cause) = lost[0].clone();
        assert_eq!(
            put(&all, auto().in_edition(edition).refusing_unwritable()).unwrap_err(),
            WriteError::Drawn {
                part: 0,
                piece,
                cause
            }
        );
    }
    let (_, v) = back(&put(&plain, auto()).unwrap().into_parts().0.exchange);
    let names: Vec<_> = v
        .views
        .iter()
        .map(|v| (v.entity, v.name.as_str()))
        .collect();
    assert_eq!(names, [(None, "All"), (None, "Section A-A")]);
    let w = put(&plain, auto().in_edition(Second)).unwrap();
    let (_, v) = back(&w.into_parts().0.exchange);
    assert!(v.views.iter().all(|v: &ViewRead| v.entity.is_some()));
    let empty = put(&Drawn::default(), auto()).unwrap();
    let none = drawn::put(&b, pmi.clone(), &auto()).unwrap();
    assert_eq!(empty.into_parts().0.text, none.into_parts().0.text);
}

/// The kind of annotation a view is said to show is that of what is in the file: a placeholder
/// left out no longer says it.
#[test]
fn a_placeholder_left_out_is_not_counted() {
    let (b, pmi, mut drawn) = everything();
    for d in &mut drawn.callouts[0].drawings {
        d.presents.clear();
    }
    for edition in [Ap242Edition::First, Ap242Edition::Third] {
        let opts = WriteOptions::default().in_edition(edition);
        let w = put(&b, pmi.clone(), &opts.drawing(drawn.clone())).unwrap();
        // The figures are checked there.
        let (read, _) = back(&w.into_parts().0.exchange);
        let shows = read.callouts[0].shows();
        assert_eq!(shows == Shows::Tolerance, edition == Ap242Edition::Third);
    }
}

/// A dimension of 0 mm is left out of the file. The callout drawn for it stays without the link,
/// which is listed; a placeholder for it goes, with its callout where nothing is drawn, and asks
/// for no edition. The plan says the same, and asked to refuse the record refuses the file.
#[test]
fn a_callout_whose_record_is_left_out_stays_as_drawn() {
    let (b, mut pmi, all) = everything();
    let Dimension { value, .. } = &mut pmi.dimensions[2];
    *value = Some(0.0);
    let record = Record::Dimension(2);
    let place = |mut c: Callout| {
        c.placeholder.clone_from(&all.callouts[0].placeholder);
        c
    };
    let mut drawn = all.clone();
    drawn.callouts[0].placeholder = None;
    drawn.views[1].default = false;
    let width = drawn.callouts[3].clone();
    let mut empty = place(width.clone());
    empty.name = "Empty".into();
    empty.drawings.clear();
    drawn.callouts.push(empty);
    let mut both = place(width);
    both.name = "Both".into();
    drawn.callouts.push(both);
    drawn.views[0].callouts = (0..9).collect();
    let opts = WriteOptions::default().without_validation().drawing(drawn);
    let w = put(&b, pmi.clone(), &opts).unwrap();
    let gone = |piece| (piece, DrawnCause::RecordLeftOut);
    assert_eq!(
        left(&w.omitted),
        [gone(Piece::Callout(7)), gone(Piece::Placeholder(8))]
    );
    let links: Vec<_> = w
        .omitted
        .iter()
        .filter(|(_, o)| matches!(o, Omitted::DrawnLink { .. }))
        .collect();
    let link = |callout| (0, Omitted::DrawnLink { callout, record });
    assert_eq!(links, [&link(3), &link(8)]);
    assert!(
        w.omitted
            .iter()
            .any(|(_, o)| matches!(o, Omitted::Pmi { record: r, .. } if *r == record))
    );
    assert_eq!((w.edition, w.needing.len()), (Ap242Edition::First, 0));
    let part = Part {
        name: "Plate",
        bodies: vec![Body::new("Plate", &b)],
        pmi: pmi.clone(),
        ..Part::default()
    };
    let plan = run(|cx| scx_step::write::plan(&[part], 0, &opts, cx)).unwrap();
    assert_eq!((plan.edition, &plan.omitted), (w.edition, &w.omitted));
    let (read, v) = back(&w.into_parts().0.exchange);
    assert_eq!(read.callouts.len(), 8);
    for c in &read.callouts {
        let bare = matches!(c.name.as_str(), "Width" | "Both");
        assert_eq!(c.links.is_empty(), bare, "{}", c.name);
        assert!(c.placeholders.is_empty() && !c.drawings.is_empty());
    }
    assert_eq!(v.model(v.views[0].model).unwrap().callouts.len(), 8);
    let e = put(&b, pmi, &opts.refusing_unwritable()).unwrap_err();
    assert!(matches!(e, WriteError::Pmi { record: r, .. } if r == record));
}

/// Each way a piece can be wrong is listed with the piece and its cause, and the rest is written;
/// asked to refuse, the write refuses the whole file with the same.
#[test]
fn what_does_not_write_refuses_the_file_or_is_left_out() {
    type Break = fn(&mut Drawn);
    let cases: Vec<(&str, Piece, Break)> = vec![
        ("number", Piece::Plane(1), |d| {
            d.planes[1].size = Some([0.0, 1.0])
        }),
        ("missing", Piece::Callout(1), |d| d.callouts[1].plane = 3),
        ("missing", Piece::Callout(1), |d| {
            d.callouts[1].related = vec![7]
        }),
        ("missing", Piece::Callout(1), |d| {
            d.callouts[1].about = vec![About::Record(Record::Datum(9))]
        }),
        ("missing", Piece::View(0), |d| d.views[0].callouts = vec![7]),
        ("empty", Piece::Callout(1), |d| {
            d.callouts[1].drawings.clear()
        }),
        ("empty", Piece::Callout(1), |d| {
            d.callouts[1].drawings = vec![drawing("", vec![])]
        }),
        ("empty", Piece::Callout(1), |d| {
            d.callouts[1].drawings = vec![drawing("", vec![vec![]])]
        }),
        ("number", Piece::Callout(2), |d| {
            d.callouts[2].drawings[0].paths =
                vec![vec![line(&[p(f64::NAN, 0.0, 0.0), p(1.0, 0.0, 0.0)])]]
        }),
        ("number", Piece::Callout(2), |d| {
            d.callouts[2].drawings[0].look.width = Some(0.0)
        }),
        ("stroke", Piece::Callout(2), |d| {
            d.callouts[2].drawings[0].paths = vec![vec![line(&[p(0.0, 0.0, 0.0)])]]
        }),
        ("stroke", Piece::Callout(0), |d| {
            d.callouts[0].drawings[0].paths = vec![vec![Stroke::Arc(Arc {
                at: at([0.0; 3]),
                radius: 1.0,
                start: 0.0,
                sweep: 7.0,
            })]]
        }),
        ("gap", Piece::Callout(1), |d| {
            d.callouts[1].drawings[0].paths[0].swap(0, 1)
        }),
        ("gap", Piece::Callout(0), |d| {
            d.callouts[0].drawings[1].paths =
                vec![vec![line(&[p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)])]]
        }),
        ("tessellated", Piece::Callout(1), |d| {
            d.callouts[1].drawings[0].filled = true
        }),
        ("triangle", Piece::Callout(1), |d| {
            d.callouts[1].drawings[0].triangles.triangles[0][0] = 4
        }),
        ("colour", Piece::Callout(1), |d| {
            d.callouts[1].drawings[0].look.colour = Some([2.0, 0.0, 0.0])
        }),
        ("font", Piece::Callout(1), |d| {
            d.callouts[1].drawings[0].look.font = Some("wavy".into())
        }),
        ("needs_record", Piece::Placeholder(0), |d| {
            d.callouts[0].about.drain(..2);
        }),
        ("leader", Piece::Placeholder(0), |d| {
            d.callouts[0].placeholder.as_mut().unwrap().leaders[0]
                .points
                .truncate(1)
        }),
        ("leader", Piece::Placeholder(0), |d| {
            d.callouts[0]
                .placeholder
                .as_mut()
                .unwrap()
                .leaders
                .swap(0, 2)
        }),
        ("number", Piece::Placeholder(0), |d| {
            d.callouts[0].placeholder.as_mut().unwrap().line_spacing = 0.0
        }),
        ("items", Piece::Callout(0), |d| {
            d.callouts[0].about.push(About::Items(vec![]))
        }),
        ("items", Piece::Callout(0), |d| {
            if let About::Items(i) = &mut d.callouts[0].about[2] {
                i[0].body = 3;
            }
        }),
        ("view_name", Piece::View(0), |d| {
            d.views[0].name = " ".into()
        }),
        ("view_name", Piece::View(1), |d| {
            d.views[1].name = "All".into()
        }),
        ("two_defaults", Piece::DefaultView(1), |d| {
            d.views[0].default = true
        }),
        ("camera", Piece::View(0), |d| {
            d.views[0].at.setup = Setup::Part46
        }),
        ("camera", Piece::View(0), |d| {
            d.views[0].at.point = p(1.0, 0.0, 0.0)
        }),
        ("number", Piece::View(0), |d| d.views[0].at.distance = 0.0),
        ("section", Piece::View(1), |d| {
            d.views[1].section = Some(Section::Union(vec![]))
        }),
        ("section", Piece::View(1), |d| {
            let mut s = d.views[1].section.take().unwrap();
            for _ in 0..32 {
                s = Section::Union(vec![s]);
            }
            d.views[1].section = Some(s);
        }),
    ];
    let (b, pmi, good) = everything();
    let mut seen = BTreeSet::new();
    for (name, piece, spoil) in cases {
        let mut d = good.clone();
        spoil(&mut d);
        let e = put(
            &b,
            pmi.clone(),
            &third().refusing_unwritable().drawing(d.clone()),
        )
        .unwrap_err();
        let WriteError::Drawn {
            part: 0, piece: at, ..
        } = &e
        else {
            panic!("{e:?}")
        };
        assert_eq!(
            (e.name(), *at),
            (format!("step_drawn_{name}").as_str(), piece),
            "{e}"
        );
        assert!(!e.one_line().to_string().is_empty());
        seen.insert(name);
        // Left out, with what stands on it, and listed; the rest is there and counted right.
        let w = put(&b, pmi.clone(), &third().drawing(d)).unwrap();
        let out: Vec<_> = left(&w.omitted).iter().map(|o| o.0).collect();
        assert_eq!(out.len(), w.omitted.len());
        assert_eq!(out[0], piece, "{name}");
        let stands = usize::from(matches!(piece, Piece::Plane(_)));
        assert_eq!(out.len(), 1 + stands, "{name} {out:?}");
        let (read, v) = back(&w.into_parts().0.exchange);
        let is = |f: fn(&Piece) -> bool| out.iter().filter(|p| f(p)).count();
        assert_eq!(
            read.callouts.len(),
            7 - is(|p| matches!(p, Piece::Callout(_)))
        );
        assert_eq!(v.views.len(), 2 - is(|p| matches!(p, Piece::View(_))));
    }
    assert_eq!(seen.len(), 16);
    // A part that is not there, or drawn twice.
    for d in [
        vec![Drawn {
            part: 1,
            ..Drawn::default()
        }],
        vec![Drawn::default(), Drawn::default()],
    ] {
        let mut opts = third();
        opts.drawn = d;
        assert_eq!(
            put(&b, pmi.clone(), &opts).unwrap_err().name(),
            "step_write_drawn_part"
        );
    }
}

/// An arc of any start and sweep has its length and its two ends when read back, a whole turn too,
/// on its own and between two lines; one of no turn is no stroke.
#[test]
fn arcs_keep_their_turn_wherever_they_start() {
    let b = block([0.0; 3], [8.0; 3]);
    let of = |arc: Arc| {
        let mut c = plain("c", "note", vec![About::Part]);
        let [from, to] = [arc.point(0.0), arc.point(1.0)];
        let out = p(50.0, 50.0, 20.0);
        c.drawings = vec![drawing(
            "note",
            vec![
                vec![Stroke::Arc(arc)],
                vec![line(&[out, from]), Stroke::Arc(arc), line(&[to, out])],
            ],
        )];
        Drawn {
            planes: vec![Plane {
                name: String::new(),
                at: at([0.0, 0.0, 20.0]),
                size: None,
            }],
            callouts: vec![c],
            ..Drawn::default()
        }
    };
    let turns = [TAU, TAU - 1e-15, TAU - 1e-11, PI, 1.0, 2e-12];
    for start in [0.0, 1.72, PI, 5.9, TAU - 1e-12, TAU, -1.72, 100.0] {
        for sweep in turns {
            let arc = Arc {
                at: frame([5.0, 5.0, 20.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
                radius: 10.0,
                start,
                sweep,
            };
            let w = put(
                &b,
                Pmi::default(),
                &WriteOptions::default().drawing(of(arc)),
            )
            .unwrap();
            assert!(w.omitted.is_empty(), "{:?}", w.omitted);
            let (read, _) = back(&w.into_parts().0.exchange);
            let paths = &read.callouts[0].drawings[0].paths;
            assert_eq!((paths[0].len(), paths[1].len()), (1, 3));
            for s in [&paths[0][0], &paths[1][1]] {
                let Stroke::Arc(got) = s else { panic!("{s:?}") };
                let off = (got.sweep - sweep).abs();
                assert!(off < 1e-13, "{start} {sweep}: {}", got.sweep);
                for t in [0.0, 0.25, 0.5, 1.0] {
                    let far = got.point(t).distance(arc.point(t));
                    assert!(far < 1e-11, "{start} {sweep} at {t}: {far}");
                }
            }
        }
    }
    let none = Arc {
        at: at([0.0; 3]),
        radius: 1.0,
        start: 1.0,
        sweep: 1e-13,
    };
    let w = put(
        &b,
        Pmi::default(),
        &WriteOptions::default().drawing(of(none)),
    )
    .unwrap();
    assert_eq!(left(&w.omitted), [(Piece::Callout(0), DrawnCause::Stroke)]);
}

/// Written in several files, a part's drawn PMI is in its own file and the assembly's in the
/// structure file; what does not write is refused by the part's own index.
#[test]
fn drawn_pmi_goes_with_its_part_into_several_files() {
    let b = block([0.0; 3], [8.0; 3]);
    let child = |part| Child::new(part, at([20.0, 0.0, 0.0]));
    let parts = [
        Part {
            name: "All",
            children: vec![child(1), child(2)],
            ..Part::default()
        },
        Part {
            name: "Bare",
            bodies: vec![Body::new("b", &b)],
            ..Part::default()
        },
        Part {
            name: "Drawn",
            bodies: vec![Body::new("b", &b)],
            ..Part::default()
        },
    ];
    let drawn = |part, name: &str| Drawn {
        part,
        planes: vec![Plane {
            name: String::new(),
            at: at([0.0; 3]),
            size: None,
        }],
        callouts: vec![plain(name, "note", vec![About::Part])],
        views: vec![view(name, vec![0])],
    };
    let names = FileNames::of_parts("all.stp", &parts);
    let opts = WriteOptions::default()
        .drawing(drawn(0, "whole"))
        .drawing(drawn(2, "part"));
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let said = |w: Written| -> Vec<(String, String)> {
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        let (read, v) = back(&w.into_parts().0.exchange);
        let names = read.callouts.iter().zip(&v.views);
        names
            .map(|(c, v)| (c.name.clone(), v.name.clone()))
            .collect()
    };
    let one = |name: &str| vec![(name.to_owned(), name.to_owned())];
    assert_eq!(said(files.structure), one("whole"));
    let of_parts: Vec<_> = files
        .parts
        .into_iter()
        .map(|p| (p.part, said(p.written)))
        .collect();
    assert_eq!(of_parts, [(1, vec![]), (2, one("part"))]);
    let mut wrong = drawn(2, "part");
    wrong.planes[0].size = Some([0.0, 1.0]);
    let opts = WriteOptions::default().refusing_unwritable().drawing(wrong);
    let e = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            WriteError::Drawn {
                part: 2,
                piece: Piece::Plane(0),
                ..
            }
        ),
        "{e:?}"
    );
}

/// A callout can show a text note or a general tolerance of the part, and its link finds the record again.
#[test]
fn callouts_of_notes_and_general_tolerances_keep_their_records() {
    let b = block([0.0; 3], [8.0; 3]);
    let pmi = Pmi {
        notes: vec![
            Note::new("BREAK EDGES", NoteOn::Part),
            Note::new("PAINT", NoteOn::Part),
        ],
        general: vec![General::new("ISO 2768-1", "m")],
        ..Pmi::default()
    };
    let about = |k| vec![About::Record(k)];
    let given = Drawn {
        planes: vec![Plane {
            name: String::new(),
            at: at([0.0; 3]),
            size: None,
        }],
        callouts: vec![
            plain("paint", "note", about(Record::Note(1))),
            plain("edges", "note", about(Record::Note(0))),
            plain("class", "general tolerance", about(Record::General(0))),
        ],
        ..Drawn::default()
    };
    let w = put(&b, pmi, &third().drawing(given)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = w.into_parts().0.exchange;
    let (read, _) = back(&ex);
    let semantic = pmi::read(&ex);
    let found: Vec<(String, Vec<String>)> = records(&read, &semantic.records())
        .into_iter()
        .map(|(name, of)| {
            let of = of.iter().map(|r| says(&semantic.parts[0].pmi, *r));
            (name, of.collect())
        })
        .collect();
    let want = [("paint", "PAINT"), ("edges", "BREAK EDGES"), ("class", "m")];
    assert_eq!(found, want.map(|(c, r)| (c.to_owned(), vec![r.to_owned()])));
}

/// Callouts that are about nothing are still their part's, in a file of two parts that share its
/// context: the figures the file states of each part are what is read of it.
#[test]
fn callouts_about_nothing_are_their_part_s() {
    let b = block([0.0; 3], [8.0; 3]);
    let part = |name, child: Option<usize>| Part {
        name,
        bodies: vec![Body::new("b", &b)],
        children: child
            .into_iter()
            .map(|part| Child::new(part, at([20.0, 0.0, 0.0])))
            .collect(),
        ..Part::default()
    };
    let drawn = |part| Drawn {
        part,
        planes: vec![Plane {
            name: String::new(),
            at: at([0.0; 3]),
            size: None,
        }],
        callouts: vec![plain("c", "note", vec![])],
        views: vec![],
    };
    let opts = WriteOptions::default().drawing(drawn(0)).drawing(drawn(1));
    let w = run(|cx| write(&[part("A", Some(1)), part("B", None)], 0, &opts, cx)).unwrap();
    let ex = w.into_parts().0.exchange;
    assert_eq!(counts::stated(&ex, &ReadOptions::default()).stated.len(), 4);
    let (read, _) = back(&ex);
    let shapes: Vec<_> = read.callouts.iter().map(|c| c.shape.unwrap()).collect();
    assert_eq!(shapes.len(), 2);
    assert_ne!(shapes[0], shapes[1]);
}

/// Two parts with drawn PMI in one file: a global model each, no two models of one name, and
/// each callout and view of its own part.
#[test]
fn each_part_has_its_own_global_model() {
    let b = block([0.0; 3], [8.0; 3]);
    let part = |child: Option<usize>| Part {
        name: "Part",
        bodies: vec![Body::new("b", &b)],
        children: child
            .into_iter()
            .map(|part| Child::new(part, at([20.0, 0.0, 0.0])))
            .collect(),
        ..Part::default()
    };
    let drawn = |part, name: &str| Drawn {
        part,
        planes: vec![Plane {
            name: String::new(),
            at: at([0.0; 3]),
            size: None,
        }],
        callouts: vec![plain("c", "note", vec![About::Part])],
        views: vec![view(name, vec![0])],
    };
    // The second part's view wants the name its global model would take.
    let opts = WriteOptions::default()
        .drawing(drawn(0, "One"))
        .drawing(drawn(1, "Part"));
    let w = run(|cx| write(&[part(Some(1)), part(None)], 0, &opts, cx)).unwrap();
    let (read, v) = back(&w.into_parts().0.exchange);
    let names: Vec<_> = v
        .models
        .iter()
        .map(|m| (m.name.as_str(), m.global))
        .collect();
    assert_eq!(
        names,
        [
            ("", true),
            ("One", false),
            ("Part (2)", true),
            ("Part", false)
        ]
    );
    let shapes: Vec<_> = read.callouts.iter().map(|c| c.shape).collect();
    assert!(shapes[0].is_some() && shapes[1].is_some() && shapes[0] != shapes[1]);
    assert_eq!(
        v.models.iter().map(|m| m.shape).collect::<Vec<_>>(),
        [shapes[0], shapes[0], shapes[1], shapes[1]]
    );
    // The assembly shows its own geometry and, through its representation, its child.
    assert_eq!(v.models[0].representations.len(), 2);
    assert_eq!(v.models[2].representations.len(), 1);
}

/// The drawings, planes, placeholders and views of the NIST files, written once more on a block,
/// read back with the same lengths, areas and places.
#[test]
fn the_drawn_pmi_of_the_nist_files_writes_again() {
    let b = block([0.0; 3], [8.0; 3]);
    for (name, ex) in files::files() {
        let opts = ReadOptions::default();
        let read = callouts::read(&ex, &opts);
        let v = views::read(&ex, &opts, &read);
        let planes: Vec<_> = read
            .planes
            .iter()
            .map(|p| Plane {
                name: p.name.clone(),
                at: p.at,
                size: p.size,
            })
            .collect();
        let place = |c: u64| read.callouts.iter().position(|x| x.entity == c).unwrap();
        let callouts: Vec<_> = read
            .callouts
            .iter()
            .map(|c| Callout {
                name: c.name.clone(),
                plane: read
                    .planes
                    .iter()
                    .position(|p| Some(&p.entity) == c.planes.first())
                    .unwrap_or(0),
                drawings: c.drawings.clone(),
                // Text: the records are not written here.
                placeholder: c.placeholders.first().map(|p| Placeholder {
                    presents: p.presents.clone(),
                    role: Role::Text,
                    at: p.at,
                    extent: p.extent,
                    line_spacing: p.line_spacing.unwrap_or(1.0),
                    leaders: vec![],
                }),
                about: vec![About::Part],
                related: c.related.iter().map(|r| place(*r)).collect(),
            })
            .collect();
        // The older camera setup has no distance: such views are not written here.
        let names = v.unique_names();
        let views: Vec<_> = v
            .views
            .iter()
            .zip(names)
            .filter(|(v, _)| v.at.setup == Setup::Practice)
            .map(|(x, name)| View {
                name,
                default: x.default,
                callouts: v
                    .model(x.model)
                    .unwrap()
                    .callouts
                    .iter()
                    .map(|c| place(*c))
                    .collect(),
                at: x.at,
                section: x.section.clone(),
            })
            .collect();
        let given = Drawn {
            part: 0,
            planes,
            callouts,
            views,
        };
        let w = put(&b, Pmi::default(), &third().drawing(given.clone()))
            .unwrap_or_else(|e| panic!("{name}: {}", e.one_line()));
        let (again, v) = back(&w.into_parts().0.exchange);
        assert_eq!(
            (again.callouts.len(), again.planes.len(), v.views.len()),
            (given.callouts.len(), given.planes.len(), given.views.len()),
            "{name}"
        );
        for (a, c) in again.callouts.iter().zip(&given.callouts) {
            assert_eq!((&a.name, a.drawings.len()), (&c.name, c.drawings.len()));
            for (a, d) in a.drawings.iter().zip(&c.drawings) {
                close(a.length(), d.length(), 1e-12);
                close(a.triangles.area(), d.triangles.area(), 1e-12);
                assert_eq!(a.paths.len(), d.paths.len());
            }
        }
        for (a, x) in v.views.iter().zip(&given.views) {
            assert_eq!((&a.name, a.default), (&x.name, x.default), "{name}");
            // A frame's axes are made unit vectors again: the last place may differ.
            let far = p(1e3, 2e3, 3e3);
            let off = a.at.at.to_world(far).distance(x.at.at.to_world(far));
            assert!(off < 1e-9, "{name} {off}");
            assert_eq!((a.at.distance, a.at.window), (x.at.distance, x.at.window));
            assert_eq!(a.section, x.section, "{name}");
        }
    }
}

/// A saved view belongs to the guide, both on its own and beside a solid in the same file.
/// There is no callout to tie the drawing to the part.
#[test]
fn a_view_of_a_wireframe_only_part_maps_its_free_curve() {
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_step::write::{CurveSet, CurveUse};

    let end = p(3.0, 4.0, 0.0);
    let segment = Curve::Line(Line::through(Point3::ORIGIN, end).unwrap());
    let guide = Part {
        name: "Guide",
        curves: vec![CurveSet {
            name: "Path",
            curves: vec![CurveUse {
                name: "Lead",
                curve: &segment,
                range: Extent1d::new(0.0, 1.0).unwrap(),
                reversed: false,
            }],
        }],
        ..Part::default()
    };
    check_wire_view(std::slice::from_ref(&guide), 0, 0, end);

    let solid = block([0.0; 3], [10.0, 8.0, 3.0]);
    let parts = [
        Part {
            name: "Assembly",
            children: vec![
                Child::new(1, at([30.0, 0.0, 0.0])),
                Child::new(2, at([0.0; 3])),
            ],
            ..Part::default()
        },
        Part {
            name: "Block",
            bodies: vec![Body::new("Solid", &solid)],
            ..Part::default()
        },
        guide,
    ];
    check_wire_view(&parts, 2, 1, end);
}

fn check_wire_view(parts: &[Part<'_>], guide: usize, bodies: usize, end: Point3) {
    use Ap242Edition::{First, Fourth, Second, Third};
    use scx_step::write::plan;

    for edition in [First, Second, Third, Fourth] {
        let opts = WriteOptions::default()
            .in_edition(edition)
            .refusing_unwritable()
            .drawing(all_of(guide));
        let planned = run(|cx| plan(parts, 0, &opts, cx)).unwrap();
        let written = run(|cx| write(parts, 0, &opts, cx)).unwrap();
        assert_eq!((planned.edition, written.edition), (edition, edition));
        assert_eq!(planned.omitted, written.omitted);
        assert!(written.omitted.is_empty());
        let (ex, imp) = read_drawn(&written.into_parts().0.text);
        assert_eq!(imp.read.bodies.len(), bodies);
        assert_eq!(imp.all_built().len(), bodies);
        assert!(imp.unbuilt.is_empty());
        let [set] = imp.curves.as_slice() else {
            panic!("expected one curve set")
        };
        assert!(set.left_out.is_empty());
        let [curve] = set.curves.as_slice() else {
            panic!("expected one curve")
        };
        let [piece] = &*curve.pieces else {
            panic!("expected one segment")
        };
        assert_eq!((set.name.as_str(), curve.name.as_str()), ("Path", "Lead"));
        let [a, b] = piece.ends();
        assert!(a.distance(Point3::ORIGIN) < 1e-10 && b.distance(end) < 1e-10);
        let tree = &imp.read.products;
        let [wire] = tree.curves.as_slice() else {
            panic!("expected one placed set")
        };
        assert_eq!(wire.entity, set.entity);
        assert_eq!(tree.parts[wire.part.unwrap()].name, "Guide");
        assert_eq!(tree.placed.len(), bodies);
        for placed in &tree.placed {
            assert_eq!(
                tree.parts[tree.instances[placed.instance].part].name,
                "Block"
            );
        }
        assert_eq!(
            get(&ex, wire.representation).name(),
            "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
        );

        let (drawn, views) = back(&ex);
        assert!(drawn.callouts.is_empty() && drawn.planes.is_empty());
        let [saved] = views.views.as_slice() else {
            panic!("expected one saved view")
        };
        assert_eq!((saved.name.as_str(), saved.at), ("All", camera()));
        let model = views.model(saved.model).unwrap();
        assert_eq!(model.representations, [wire.representation]);
        let [owner] = callouts::instances_of(&ex, model.shape.unwrap(), tree)[..] else {
            panic!("expected one instance of the guide")
        };
        assert_eq!(Some(tree.instances[owner].part), wire.part);
        assert!(model.callouts.is_empty() && !model.global);
        let global = views.models.iter().find(|m| m.global).unwrap();
        assert_eq!(global.representations, model.representations);
        let shown = views.shown(&ex, &imp.read, &imp.built);
        assert_eq!(shown.len(), 2);
        assert!(shown.values().all(|s| s.bodies.is_empty()));
    }
}

/// A view shows a mesh as it shows a body: one that is all the part has, one beside a solid and
/// one of the solid, each once. An identifier on the solid's record stays where it was.
#[test]
fn a_view_shows_the_meshes_of_its_part() {
    let (b, pmi) = plate();
    let face = |z: f64| {
        let points = vec![p(0.0, 0.0, z), p(10.0, 0.0, z), p(0.0, 10.0, z)];
        (points, vec![MeshFace::new(vec![[0, 1, 2]])])
    };
    let lone = |z: f64| {
        let (points, faces) = face(z);
        Mesh::new("one", points, faces)
    };
    let mut tied = lone(10.0);
    tied.body = Some(0);
    let uuid = "0a1b2c3d-0000-5000-8000-000000000001";
    let identifier = || Identifier {
        uuid: uuid.into(),
        version: Version::V5,
        on: vec![Target::Record {
            part: 0,
            record: Record::Datum(0),
        }],
    };
    for (solid, meshes) in [
        (false, vec![lone(0.0)]),
        (true, vec![lone(50.0)]),
        (true, vec![tied.clone()]),
        (true, vec![lone(50.0), tied]),
    ] {
        let count = meshes.len();
        let mut opts = WriteOptions::default().with_meshes(meshes).drawing(Drawn {
            part: 0,
            views: vec![view("All", vec![])],
            ..Drawn::default()
        });
        let part = if solid {
            opts = opts.identifying(Ids {
                identifiers: vec![identifier()],
                ..Ids::default()
            });
            Part {
                name: "P",
                bodies: vec![Body::new("b", &b)],
                pmi: pmi.clone(),
                ..Part::default()
            }
        } else {
            Part {
                name: "P",
                ..Part::default()
            }
        };
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        let (ex, imp) = read_drawn(&w.into_parts().0.text);
        let (_, v) = back(&ex);
        let shown = v.shown(&ex, &imp.read, &imp.built);
        // The global model and the view.
        assert_eq!((v.views.len(), shown.len()), (1, 2), "{solid} {count}");
        for of in shown.values() {
            assert_eq!(of.bodies.len(), usize::from(solid));
            assert_eq!(of.meshes, (0..count).collect::<Vec<_>>());
        }
        if solid {
            let ids = scx_step::ids::read(&ex);
            assert_eq!(ids.identifiers.len(), 1);
            assert_eq!(ids.identifiers[0].uuid, uuid);
            let on = &ids.identifiers[0].on;
            let feature = |t: &scx_step::ids::FileTarget| match t {
                scx_step::ids::FileTarget::Pmi(id) => ex.get(*id).unwrap().has("DATUM_FEATURE"),
                _ => false,
            };
            assert!(!on.is_empty() && on.iter().all(feature), "{on:?}");
        }
    }
}

/// A part with a body and a component has its views left out of its own file, which has not the
/// component, and they are listed, planned and refused as such; in one file they are written.
#[test]
fn views_of_a_part_whose_components_are_elsewhere_are_left_out() {
    let b = block([0.0; 3], [8.0; 3]);
    let parts = [
        Part {
            name: "Mixed",
            bodies: vec![Body::new("b", &b)],
            children: vec![Child::new(1, at([20.0, 0.0, 0.0]))],
            ..Part::default()
        },
        Part {
            name: "Peg",
            bodies: vec![Body::new("b", &b)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().drawing(Drawn {
        part: 0,
        planes: vec![Plane {
            name: String::new(),
            at: at([0.0; 3]),
            size: None,
        }],
        callouts: vec![plain("note", "note", vec![About::Part])],
        views: vec![view("one", vec![0]), view("two", vec![])],
    });
    let whole = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(whole.omitted.is_empty());
    let (ex, imp) = read_drawn(&whole.into_parts().0.text);
    let (_, v) = back(&ex);
    let shown = v.shown(&ex, &imp.read, &imp.built);
    assert!(!shown.is_empty() && shown.values().all(|s| s.bodies.len() == 2));
    let names = FileNames::of_parts("all.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let plan = run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap();
    let mixed = &files.parts[0].written;
    assert_eq!(mixed.omitted, plan.parts[0].plan.omitted);
    let gone = [0, 1].map(|k| (Piece::View(k), DrawnCause::Components));
    assert_eq!(left(&mixed.omitted), gone);
    assert!(files.structure.omitted.is_empty());
    let (read, v) = back(&parse(&mixed.clone().into_parts().0.text).unwrap().exchange);
    assert_eq!((read.callouts.len(), v.views.len()), (1, 0));
    let e = run(|cx| write_files(&parts, 0, &names, &opts.clone().refusing_unwritable(), cx));
    assert!(
        matches!(
            e,
            Err(WriteError::Drawn {
                part: 0,
                piece: Piece::View(0),
                cause: DrawnCause::Components,
            })
        ),
        "{e:?}"
    );
}

/// In several files a view shows its own part's meshes only, whichever of the two parts comes
/// first: a triangle of the parent is in the parent's file, once, and not in the peg's.
#[test]
fn a_view_of_a_part_s_file_shows_no_mesh_of_another() {
    let b = block([0.0; 3], [8.0; 3]);
    for (parent, peg) in [(0, 1), (1, 0)] {
        let mut parts = ["Peg"; 2].map(|name| Part {
            name,
            bodies: vec![Body::new("b", &b)],
            ..Part::default()
        });
        parts[parent].name = "Mixed";
        parts[parent].children = vec![Child::new(peg, at([20.0, 0.0, 0.0]))];
        let opts = WriteOptions::default()
            .with_meshes([triangle(parent)])
            .drawing(all_of(peg));
        let names = FileNames::of_parts("all.stp", &parts);
        let files = run(|cx| write_files(&parts, parent, &names, &opts, cx)).unwrap();
        assert!(files.structure.omitted.is_empty() && files.structure.meshes.is_empty());
        let text = files.structure.into_parts().0.text;
        assert!(!text.contains("TESSELLATED"));
        assert_eq!(files.parts.len(), 2);
        for of in files.parts {
            assert!(of.written.omitted.is_empty(), "{:?}", of.written.omitted);
            let own = usize::from(of.part == parent);
            let (ex, imp) = read_drawn(&of.written.into_parts().0.text);
            assert_eq!(imp.meshes.len(), own);
            // The peg's global model and its view; the parent has neither.
            let views = 1 - own;
            assert_eq!(shown_in(&ex, &imp), (views, vec![(1, 0); 2 * views]));
        }
    }
}

/// A part with a mesh and no body has no file: its views are in the structure file and show the
/// mesh there, and so does a view of the assembly, for which the bodies are in their own files.
#[test]
fn a_view_in_the_structure_file_shows_the_meshes_there() {
    let b = block([0.0; 3], [8.0; 3]);
    let child = |part| Child::new(part, at([20.0, 0.0, 0.0]));
    let parts = [
        Part {
            name: "All",
            children: vec![child(1), child(2)],
            ..Part::default()
        },
        Part {
            name: "Peg",
            bodies: vec![Body::new("b", &b)],
            ..Part::default()
        },
        Part {
            name: "Skin",
            ..Part::default()
        },
    ];
    let names = FileNames::of_parts("all.stp", &parts);
    for of in [0, 2] {
        let opts = WriteOptions::default()
            .with_meshes([triangle(1), triangle(2)])
            .drawing(all_of(of));
        let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
        assert!(files.structure.omitted.is_empty());
        let places: Vec<_> = files.structure.meshes.iter().map(|m| m.0).collect();
        assert_eq!(places, [1]);
        let ex = parse(&files.structure.into_parts().0.text)
            .unwrap()
            .exchange;
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        assert_eq!(shown_in(&ex, &imp), (1, vec![(0, 1); 2]), "{of}");
    }
}

/// A triangle of no body, for part `part`.
fn triangle(part: usize) -> Mesh {
    let corners = vec![p(0.0, 0.0, 50.0), p(10.0, 0.0, 50.0), p(0.0, 10.0, 50.0)];
    let mut mesh = Mesh::new("one", corners, vec![MeshFace::new(vec![[0, 1, 2]])]);
    mesh.part = part;
    mesh
}

/// One view of the part `part`.
fn all_of(part: usize) -> Drawn {
    Drawn {
        part,
        views: vec![view("All", vec![])],
        ..Drawn::default()
    }
}

/// The number of views of a file, and of bodies and meshes each of its models shows.
fn shown_in(ex: &Exchange, imp: &Import) -> (usize, Vec<(usize, usize)>) {
    let (_, v) = back(ex);
    let shown = v.shown(ex, &imp.read, &imp.built);
    let counts = shown.values().map(|s| (s.bodies.len(), s.meshes.len()));
    (v.views.len(), counts.collect())
}

/// Requests for bodies there are not are listed before all else, and change nothing of what the
/// file needs its edition for.
#[test]
fn requests_for_no_body_leave_the_needs_as_they_are() {
    let (b, pmi, given) = everything();
    let plain = third().drawing(given);
    let ball = scx_p21::part42::geom::Solid::Sphere {
        radius: 1.0,
        centre: [0.0; 3],
    };
    let asked = (1..200).fold(plain.clone(), |o, k| o.with_primitive(0, k, ball));
    let (without, with) = (
        put(&b, pmi.clone(), &plain).unwrap(),
        put(&b, pmi, &asked).unwrap(),
    );
    assert!(!without.needing.is_empty());
    assert_eq!(with.needing, without.needing);
    assert_eq!(with.omitted.len(), without.omitted.len() + 199);
    assert_eq!(with.omitted[199..], without.omitted[..]);
    assert_eq!(with.into_parts().0.text, without.into_parts().0.text);
}
