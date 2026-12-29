// Written for solidcorex. Apache-2.0.
//! What a caller does with the callouts read: draws them as lines and triangles, finds the
//! records and the placed components they are about, and compares the figures the file states of
//! them.

use scx_num::fmath::cos;
use scx_step::callouts::figures::{Figure, check, stated};
use scx_step::callouts::{Look, NotFlat, Triangles, instances_of};
use scx_step::pmi::{self, Record};
use scx_step::write::{Body, Child, Part, WriteOptions, write};

use super::files::files;
use super::*;

fn of(paths: Vec<Vec<Stroke>>, filled: bool) -> Drawing {
    Drawing {
        entity: 0,
        presents: String::new(),
        paths,
        filled,
        triangles: Triangles::default(),
        look: Look::default(),
    }
}

fn at(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> scx_num::frame::Frame {
    let v = scx_num::vector3d::Vec3::from_array;
    scx_num::frame::Frame::new(Point3::from_array(o), v(z), v(x)).unwrap()
}

fn circle(radius: f64, start: f64, sweep: f64) -> Stroke {
    Stroke::Arc(Arc {
        at: at([10.0, 20.0, 30.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
        radius,
        start,
        sweep,
    })
}

/// The points of the plane of [`circle`], from its centre.
fn on_plane(points: &[[f64; 2]]) -> Stroke {
    let f = at([10.0, 20.0, 30.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]);
    let place = |p: &[f64; 2]| f.to_world(Point3::new(p[0], p[1], 0.0));
    Stroke::Line(points.iter().map(place).collect())
}

/// Every point of an arc's lines is on the arc and none of the arc is further from them than was
/// asked for, nor much nearer than it need be; strokes that meet share a point.
#[test]
fn arcs_are_as_near_to_their_lines_as_asked() {
    let centre = Point3::new(10.0, 20.0, 30.0);
    for (radius, sweep) in [(5.0, TAU), (0.01, 1.0), (300.0, 0.3)] {
        for within in [1.0, 0.1, 1e-3, 1e-5] {
            let lines = of(vec![vec![circle(radius, 0.7, sweep)]], false)
                .polylines(within)
                .unwrap();
            let [line] = &lines[..] else { panic!() };
            assert!(
                line.iter()
                    .all(|p| (p.distance(centre) - radius).abs() < 1e-12 * radius.max(1.0))
            );
            let turn = sweep / (line.len() - 1) as f64;
            let off = radius * (1.0 - cos(0.5 * turn));
            assert!(
                off <= within * (1.0 + 1e-9),
                "{radius} {sweep} {within}: {off}"
            );
            // One line less would be too far off, or turn by more than an eighth of a circle.
            let wider = sweep / (line.len() - 2).max(1) as f64;
            assert!(
                line.len() == 2
                    || wider > TAU / 8.0
                    || radius * (1.0 - cos(0.5 * wider)) > within * (1.0 - 1e-9)
            );
        }
    }
    let joined = of(
        vec![vec![
            on_plane(&[[9.0, 0.0], [5.0, 0.0]]),
            circle(5.0, 0.0, TAU / 4.0),
            on_plane(&[[0.0, 5.0], [0.0, 9.0]]),
        ]],
        false,
    );
    let lines = joined.polylines(1.0).unwrap();
    assert_eq!(lines[0].len(), 5);
    assert_eq!(joined.areas(1.0).unwrap(), Triangles::default());
    for (within, why) in [
        (0.0, NotFlat::Within),
        (-1.0, NotFlat::Within),
        (f64::NAN, NotFlat::Within),
        (1e-14, NotFlat::TooMuch),
    ] {
        assert_eq!(joined.polylines(within), Err(why), "{within}");
    }
}

/// A filled square with a round hole and an island in it has the area of the three, by the
/// inscribed polygons; an open boundary is closed. Boundaries that cross, or leave their plane,
/// say so.
#[test]
fn filled_areas_are_triangles_between_their_boundaries() {
    let square = |r: f64| on_plane(&[[-r, -r], [r, -r], [r, r], [-r, r], [-r, -r]]);
    let d = of(
        vec![
            vec![circle(3.0, 1.0, TAU)],
            vec![square(5.0)],
            vec![square(1.0)],
        ],
        true,
    );
    let t = d.areas(1e-4).unwrap();
    let n = (d.polylines(1e-4).unwrap()[0].len() - 1) as f64;
    let hole = 0.5 * n * 9.0 * scx_num::fmath::sin(TAU / n);
    assert!(
        (t.area() - (100.0 - hole + 4.0)).abs() < 1e-9,
        "{}",
        t.area()
    );
    assert!((hole - 9.0 * PI).abs() < 2e-3);
    let normals = t.corners().map(|[a, b, c]| (b - a).cross(c - a));
    let turns: Vec<f64> = normals.map(|n| n.z).collect();
    assert!(turns.iter().all(|z| *z > 0.0) || turns.iter().all(|z| *z < 0.0));
    // Open, and one that only goes there and back.
    let open = on_plane(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0]]);
    let slit = on_plane(&[[9.0, 9.0], [10.0, 9.0], [9.0, 9.0]]);
    let t = of(vec![vec![open], vec![slit]], true).areas(0.1).unwrap();
    assert!((t.area() - 6.0).abs() < 1e-12);
    let crossed = on_plane(&[[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 3.0]]);
    assert_eq!(
        of(vec![vec![crossed]], true).areas(0.1),
        Err(NotFlat::Crossing)
    );
    let mut bent = vec![square(5.0)];
    bent.push(Stroke::Line(vec![
        Point3::ORIGIN,
        Point3::new(1.0, 0.0, 0.0),
    ]));
    assert_eq!(of(vec![bent], true).areas(0.1), Err(NotFlat::Warped));
    // A tessellated drawing has its own.
    let mut own = of(vec![vec![square(5.0)]], true);
    own.triangles = Triangles {
        points: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        triangles: vec![[0, 1, 2]],
    };
    assert_eq!(own.areas(0.1).unwrap(), own.triangles);
}

/// Of a callout of a line of 3 in and half a circle of radius 1 in: the length `3 + π` and the
/// centre `(3 · 0 + π · 2/π) / (3 + π)` above the line, stated of the callout; and the line's own
/// of the occurrence, once wrong. One property's figures are of a part, and no annotation's.
#[test]
fn the_figures_of_a_callout_are_compared_with_its_lines() {
    let length = 3.0 + PI;
    let ex = file(
        AP242,
        INCH,
        &format!(
            "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102,#103));\n\
             #102=ANNOTATION_CURVE_OCCURRENCE('',(),#104);\n#103=ANNOTATION_CURVE_OCCURRENCE('',(),#105);\n\
             #104=POLYLINE('',(#106,#107));\n#106=CARTESIAN_POINT('',(-1.5,0.,0.));\n#107=CARTESIAN_POINT('',(1.5,0.,0.));\n\
             #105=TRIMMED_CURVE('',#108,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({PI:?})),.T.,.PARAMETER.);\n\
             #108=CIRCLE('',#109,1.);\n#109=AXIS2_PLACEMENT_3D('',#110,$,$);\n#110=CARTESIAN_POINT('',(0.,0.,0.));\n\
             #120=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',#101,#100);\n\
             #121=PROPERTY_DEFINITION('pmi validation property','',#120);\n#122=PROPERTY_DEFINITION_REPRESENTATION(#121,#123);\n\
             #123=REPRESENTATION('',(#124,#125),#5);\n\
             #124=MEASURE_REPRESENTATION_ITEM('polyline curve length',POSITIVE_LENGTH_MEASURE({length:?}),#1);\n\
             #125=CARTESIAN_POINT('polyline centre point',(0.,{:?},0.));\n\
             #131=PROPERTY_DEFINITION('pmi validation property','',#102);\n#132=PROPERTY_DEFINITION_REPRESENTATION(#131,#133);\n\
             #133=REPRESENTATION('',(#134,#135,#136),#5);\n\
             #134=MEASURE_REPRESENTATION_ITEM('polyline curve length',POSITIVE_LENGTH_MEASURE(76.2),#6);\n\
             #135=CARTESIAN_POINT('polyline centre point',(0.,0.1,0.));\n\
             #136=CARTESIAN_POINT('tessellated surface centre point',(0.,0.,0.));\n\
             #141=PROPERTY_DEFINITION('pmi validation property','',#13);\n#142=PROPERTY_DEFINITION_REPRESENTATION(#141,#123);\n",
            2.0 / length
        ),
    );
    let opts = ReadOptions::default();
    let r = read(&ex, &opts);
    let s = stated(&ex, &opts, &r).stated;
    assert_eq!(
        s.iter().map(|s| s.on).collect::<Vec<_>>(),
        [101, 101, 102, 102, 102]
    );
    let Figure::PolylineLength(mm) = s[0].figure else {
        panic!()
    };
    assert!((mm - 25.4 * length).abs() < 1e-12);
    let bad = check(&s, &r);
    let [centre, nothing] = &bad[..] else {
        panic!("{bad:?}")
    };
    let (Figure::PolylineCentre(said), Some(Figure::PolylineCentre(is))) =
        (centre.stated, centre.read)
    else {
        panic!("{centre:?}")
    };
    near(said, [0.0, 2.54, 0.0]);
    near(is, [0.0; 3]);
    assert_eq!((nothing.on, nothing.read), (102, None));
}

/// The figures the NIST files state of 290 tessellated callouts and 20 polyline ones are what is
/// read; but for ten of `ctc_05`, whose lengths and centres leave out what fills a leader's end.
#[test]
fn the_figures_the_nist_files_state_of_their_callouts_are_what_is_read() {
    let files = files();
    if files.is_empty() {
        return;
    }
    let mut n = [0; 8];
    for (name, ex) in files {
        let opts = ReadOptions::default();
        let r = read(&ex, &opts);
        let s = stated(&ex, &opts, &r).stated;
        for s in &s {
            n[match s.figure {
                Figure::PolylineLength(_) => 0,
                Figure::PolylineCentre(_) => 1,
                Figure::Segments(_) => 2,
                Figure::CurveLength(_) => 3,
                Figure::CurveCentre(_) => 4,
                Figure::Facets(_) => 5,
                Figure::Area(_) => 6,
                Figure::AreaCentre(_) => 7,
            }] += 1;
        }
        let bad = check(&s, &r);
        let lengths = bad
            .iter()
            .filter(|b| matches!(b.stated, Figure::PolylineLength(_)));
        let own = if name == "ctc_05_asme1_ap242-e1" {
            10
        } else {
            0
        };
        assert_eq!(
            (lengths.count(), bad.len()),
            (own, 2 * own),
            "{name} {bad:?}"
        );
    }
    assert_eq!(n, [20, 20, 223, 290, 290, 101, 41, 41]);
}

/// Two uses of a sub-assembly of two plates, and a callout of the whole about a face of the
/// second plate: the way leads to that plate in the one or the other use, and to no other
/// instance. A callout of the plate itself is at every use of it.
#[test]
fn a_callout_on_a_placed_component_finds_its_instance() {
    let v = |x: f64| [scx_num::units::Length::from_mm(x); 3];
    let doc = scx_brep::Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let frame = |x: f64| at([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let b = scx_make::block(&frame(0.0), v(4.0), &mut plain.cx(&doc))
        .unwrap()
        .body;
    let child = |part, x: f64| Child::new(part, frame(x));
    let parts = [
        Part {
            name: "all",
            children: vec![child(1, 0.0), child(1, 100.0)],
            ..Part::default()
        },
        Part {
            name: "pair",
            children: vec![child(2, 0.0), child(2, 10.0)],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            ..Part::default()
        },
    ];
    let w = write(&parts, 0, &WriteOptions::default(), &mut plain.cx(&doc)).unwrap();
    let text = w.into_parts().0.text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    let named = |name: &str| {
        tree.parts
            .iter()
            .find(|p| p.name == name)
            .unwrap()
            .definition
    };
    // The uses in each part, and each part's shape, by their entities.
    let used = |within: u64| -> Vec<u64> {
        let uses = ex
            .instances()
            .filter(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        uses.filter(|(_, e)| e.params()[3].as_ref_id() == Some(within))
            .map(|u| u.0)
            .collect()
    };
    let shape = |of: u64| {
        let mut all = ex
            .instances()
            .filter(|(_, e)| e.name() == "PRODUCT_DEFINITION_SHAPE");
        all.find(|(_, e)| e.params()[2].as_ref_id() == Some(of))
            .unwrap()
            .0
    };
    let (pairs, plates) = (used(named("all")), used(named("pair")));
    let find = |name: &str| ex.instances().find(|(_, e)| e.has(name)).unwrap().0;
    let (context, face) = (
        find("GEOMETRIC_REPRESENTATION_CONTEXT"),
        find("ADVANCED_FACE"),
    );
    let (all, plate) = (shape(named("all")), shape(named("plate")));
    let more = format!(
        "#9000=DRAUGHTING_MODEL('',(#9001,#9002,#9003,#9004),#{context});\n\
         #9001=DRAUGHTING_CALLOUT('deep',());\n#9002=DRAUGHTING_CALLOUT('plate',());\n\
         #9003=DRAUGHTING_CALLOUT('sub',());\n#9004=DRAUGHTING_CALLOUT('wrong',());\n\
         #9010=SHAPE_ASPECT('',$,#{plate},.T.);\n#9011=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#9010,$,#{face});\n\
         #9020=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#{},#{}));\n\
         #9021=COMPONENT_PATH_SHAPE_ASPECT('',$,#{all},.T.,#9020,#9010);\n\
         #9022=COMPONENT_PATH_SHAPE_ASPECT('',$,#{all},.T.,#{},#9010);\n\
         #9023=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',*,*,'',(#{},#{}));\n\
         #9024=COMPONENT_PATH_SHAPE_ASPECT('',$,#{all},.T.,#9023,#9010);\n\
         #9030=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#9021,#9000,#9001);\n\
         #9031=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#9010,#9000,#9002);\n\
         #9032=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#9022,#9000,#9003);\n\
         #9033=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#9024,#9000,#9004);\n",
        pairs[1], plates[0], plates[1], plates[0], pairs[1]
    );
    let end = text.rfind("ENDSEC;").unwrap();
    let text = format!("{}{more}{}", &text[..end], &text[end..]);
    let ex = scx_p21::parse(&text).unwrap().exchange;
    let r = read(&ex, &ReadOptions::default());
    assert_eq!(why(&r), [(9024, &Skip::Path)]);
    let [deep, of_plate, sub, wrong] = &r.callouts[..] else {
        panic!()
    };
    assert_eq!((deep.shape, of_plate.shape), (Some(all), Some(plate)));
    assert_eq!(deep.links[0].to, LinkTo::Component { aspect: 9010 });
    assert_eq!(r.aspects[&9010], [FileItem::Face(face)]);
    assert_eq!(r.paths[&9021], [pairs[1], plates[0]]);
    let origins = |of: Vec<usize>| -> Vec<f64> {
        let place = |k: usize| {
            tree.instances[k]
                .world
                .placed()
                .unwrap()
                .apply(Point3::ORIGIN)
                .x
        };
        of.into_iter().map(place).collect()
    };
    assert_eq!(origins(r.components(&deep.links[0], &tree)), [100.0]);
    // The way starts in the sub-assembly: once for each use of that.
    assert_eq!(origins(r.components(&sub.links[0], &tree)), [10.0, 110.0]);
    assert_eq!(origins(r.components(&wrong.links[0], &tree)), [0.0; 0]);
    assert_eq!(origins(r.components(&of_plate.links[0], &tree)), [0.0; 0]);
    assert_eq!(
        origins(instances_of(&ex, plate, &tree)),
        [0.0, 10.0, 100.0, 110.0]
    );
    assert_eq!(origins(instances_of(&ex, all, &tree)), [0.0]);
}

/// Every link of a NIST file to a dimension, tolerance, datum or datum target finds the record
/// [`pmi::read`] has of it, of the callout's part and of its kind, or one it did not read.
#[test]
fn the_links_of_the_nist_files_find_their_records() {
    let files = files();
    if files.is_empty() {
        return;
    }
    let (mut found, mut sized, mut lost) = (0, 0, Vec::new());
    let mut unlisted: Vec<(String, String)> = Vec::new();
    for (name, ex) in files {
        let r = read(&ex, &ReadOptions::default());
        let p = pmi::read(&ex);
        let by_entity = p.records();
        let skipped: Vec<u64> = p.skipped.iter().map(|s| s.entity).collect();
        for (c, l) in r
            .callouts
            .iter()
            .flat_map(|c| c.links.iter().map(move |l| (c, l)))
        {
            if !matches!(
                l.to,
                LinkTo::Dimension | LinkTo::Tolerance | LinkTo::Datum | LinkTo::DatumTarget
            ) {
                continue;
            }
            let records: Vec<_> = by_entity.get(&l.definition).copied().into_iter().collect();
            if records.is_empty() {
                if !skipped.contains(&l.definition) {
                    unlisted.push((
                        name[..6].to_owned(),
                        ex.get(l.definition).unwrap().name().to_owned(),
                    ));
                }
                lost.push(name[..6].to_owned());
            }
            for (part, record) in records {
                found += 1;
                assert_eq!(Some(p.parts[part].shape), c.shape, "{name}");
                // A size on a datum feature is the record of the datum it establishes.
                let establishes = matches!(record, Record::Dimension(k)
                    if p.parts[part].pmi.dimensions[k].datum.is_some());
                if l.to == LinkTo::Datum && establishes {
                    assert_eq!(&name[..6], "stc_07");
                    sized += 1;
                    continue;
                }
                assert!(
                    matches!(
                        (l.to, record),
                        (LinkTo::Dimension, Record::Dimension(_))
                            | (LinkTo::Tolerance, Record::Tolerance(_) | Record::Overall(_))
                            | (LinkTo::Datum, Record::Datum(_))
                            | (LinkTo::DatumTarget, Record::Target(_))
                    ),
                    "{name} {l:?} {record:?}"
                );
            }
        }
    }
    // Four of those found are the datum of `stc_07` that a size establishes. The two lost are the
    // one tolerance of each file that `pmi::read` skips, as it has no items.
    assert_eq!((found, sized), (997, 4));
    assert_eq!(lost, ["ftc_06", "stc_08"]);
    assert_eq!(unlisted, []);
}

/// A bow tie whose halves cancel is refused as one whose halves do not, and a slit is no area.
#[test]
fn a_bow_tie_is_refused_whatever_its_sum() {
    let area = |points: &[[f64; 2]]| {
        let path = vec![on_plane(points)];
        of(vec![path], true).areas(0.1).map(|t| t.triangles.len())
    };
    let even = [[0., 0.], [4., 4.], [4., 0.], [0., 4.], [0., 0.]];
    let uneven = [[0., 0.], [4., 4.], [4., 0.], [0., 3.], [0., 0.]];
    assert_eq!(area(&even), Err(NotFlat::Crossing));
    assert_eq!(area(&uneven), Err(NotFlat::Crossing));
    assert_eq!(area(&[[0., 0.], [4., 1.], [8., 2.], [0., 0.]]), Ok(0));
}
