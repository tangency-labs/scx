// Written for solidcorex. Apache-2.0.
//! PMI on what is of the part and no body: its construction geometry and its free curves. The file
//! names the one entity each is written as, in the representation that lists it.

use std::collections::{BTreeMap, BTreeSet};

use super::*;
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_p21::protocol::Ap242Edition::{First, Fourth, Second, Third};
use scx_step::pmi::{Note, NoteOn, on_items};
use scx_step::write::{Construction, CurveSet, CurveUse, FileNames, Omitted, plan, write_files};

/// The places the file's own lists have for its construction geometry and its curves, set by set: as
/// the writer was given them.
fn as_listed(read: &Read, imp: &Import) -> scx_step::pmi::OnBodies {
    let tree = &imp.read.products;
    on_items(read, &imp.built, |_, id| {
        // The place of the one at `k` of all among those of its part.
        let among = |parts: &[Option<usize>], k: usize| {
            parts[..k].iter().filter(|p| **p == parts[k]).count()
        };
        let parts: Vec<_> = tree.construction.iter().map(|i| i.part).collect();
        if let Some(k) = tree.construction.iter().position(|i| i.entity == id) {
            return vec![On::of_part(Item::Construction(among(&parts, k)))];
        }
        let parts: Vec<_> = tree.curves.iter().map(|s| s.part).collect();
        for (k, placed) in tree.curves.iter().enumerate() {
            let set = among(&parts, k);
            if placed.entity == id {
                return vec![On::of_part(Item::Curves(set))];
            }
            let read = imp.curves.iter().find(|c| c.entity == placed.entity);
            let curve = read.and_then(|c| c.curves.iter().position(|c| c.entity == id));
            if let Some(curve) = curve {
                return vec![On::of_part(Item::Curve { set, curve })];
            }
        }
        vec![]
    })
}

fn text(w: Written) -> String {
    w.into_parts().0.text
}

fn offset(z: f64) -> Construction<'static> {
    Construction::Plane {
        name: "offset",
        frame: at([0.0, 0.0, z]),
    }
}

fn drill() -> Construction<'static> {
    Construction::Axis {
        name: "drill",
        origin: Point3::new(2.0, 3.0, 0.0),
        direction: at([0.0; 3]).z(),
    }
}

fn pin_point() -> Construction<'static> {
    Construction::Point {
        name: "pin",
        position: Point3::new(2.0, 3.0, 2.0),
    }
}

fn construction(k: usize) -> On {
    On::of_part(Item::Construction(k))
}

fn curve(set: usize, curve: usize) -> On {
    On::of_part(Item::Curve { set, curve })
}

fn datum(letters: &str, items: Vec<On>) -> Datum<On> {
    Datum {
        letters: letters.into(),
        items,
    }
}

fn parallel(name: &str, to_datum: &str, items: Vec<On>) -> Tolerance<On> {
    let datums = vec![to(to_datum, None)];
    tol(
        ToleranceKind::Parallelism,
        name,
        0.05,
        Zone::Width,
        None,
        datums,
        items,
    )
}

/// The construction plane is datum A, the top face is parallel to it.
fn over_the_plane(b: &Brep) -> Pmi<On> {
    let top = on(0, Item::Face(plane(b, 2, 3.0)));
    Pmi {
        datums: vec![datum("A", vec![construction(0)])],
        tolerances: vec![parallel("F1", "A", vec![top])],
        ..Pmi::default()
    }
}

/// The usages of the file that name `#item`: the aspects they are of and the representations.
fn usages(ex: &Exchange, item: u64) -> Vec<(u64, u64)> {
    let kinds = [
        "GEOMETRIC_ITEM_SPECIFIC_USAGE",
        "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
    ];
    let all = kinds.into_iter().flat_map(|kind| named(ex, kind));
    let of = all.filter(|(_, u)| match &u.params()[4] {
        Param::Ref(id) => *id == item,
        Param::Typed { value, .. } => matches!(&**value, Param::List(l) if l.iter().any(|p| matches!(p, Param::Ref(id) if *id == item))),
        Param::List(l) => l.iter().any(|p| matches!(p, Param::Ref(id) if *id == item)),
        _ => false,
    });
    of.map(|(_, u)| (rid(&u.params()[2]), rid(&u.params()[3])))
        .collect()
}

/// The aspect the datum `letters` is on.
fn datum_on(ex: &Exchange, letters: &str) -> Vec<u64> {
    let (datum, _) = named(ex, "DATUM")
        .into_iter()
        .find(|(_, d)| d.params()[4].as_str() == Some(letters))
        .unwrap();
    named(ex, "SHAPE_ASPECT_RELATIONSHIP")
        .into_iter()
        .filter(|(_, r)| rid(&r.params()[3]) == datum)
        .map(|(_, r)| rid(&r.params()[2]))
        .collect()
}

#[test]
fn a_construction_plane_is_a_datum_in_every_edition_of_a_part_placed_twice() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let pmi = over_the_plane(&b);
    for edition in [First, Second, Third, Fourth] {
        let children = vec![
            Child::new(1, at([0.0; 3])),
            Child::new(1, at([30.0, 0.0, 0.0])),
        ];
        let pair = Part {
            name: "pair",
            children,
            ..Part::default()
        };
        let plate = Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            construction: vec![offset(2.0)],
            pmi: pmi.clone(),
            ..Part::default()
        };
        // Edition 1 has no property on a tolerance to state its figures in.
        let opts = WriteOptions::default().in_edition(edition);
        let opts = opts.without_validation();
        let w = run(|cx| write(&[pair, plate], 0, &opts, cx)).unwrap();
        assert_eq!((w.edition, &w.omitted[..]), (edition, &[][..]));
        let (ex, imp) = read_back(&text(w));

        // One plane of that name, in the list and under the datum.
        let planes = named(&ex, "PLANE");
        let offsets = planes.iter();
        let offsets = offsets.filter(|(_, p)| p.params()[0].as_str() == Some("offset"));
        assert_eq!(offsets.count(), 1);
        assert_eq!(planes.len(), 6 + 1);
        let [item] = &imp.read.products.construction[..] else {
            panic!("{:?}", imp.read.products.construction);
        };
        let [(aspect, rep)] = usages(&ex, item.entity)[..] else {
            panic!("one usage")
        };
        assert_eq!(rep, item.representation);
        assert_eq!(kind(&ex, rep), "CONSTRUCTIVE_GEOMETRY_REPRESENTATION");
        assert_eq!(datum_on(&ex, "A"), [aspect]);
        let (origin, z, _) = placement(&ex, rid(&get(&ex, item.entity).params()[1]));
        assert_eq!((origin, z), ([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]));

        // Both occurrences are of the part that has it.
        let tree = &imp.read.products;
        assert_eq!(tree.placed.len(), 2);
        let placed = |i| tree.construction_of(i).count();
        assert_eq!((0..tree.instances.len()).map(placed).sum::<usize>(), 2);

        let read = read_pmi(&ex);
        assert_eq!((read.skipped.len(), read.partial.len()), (0, 0));
        let got = as_listed(&read, &imp);
        let [part] = &got.parts[..] else {
            panic!("{:?}", got.parts)
        };
        assert_eq!(part.left, []);
        assert_eq!(part.pmi.datums, pmi.datums);
        let [back] = &part.pmi.tolerances[..] else {
            panic!("{:?}", part.pmi.tolerances)
        };
        assert_eq!(back.kind, ToleranceKind::Parallelism);
        assert_eq!(
            (back.value_mm, &back.datums),
            (0.05, &pmi.tolerances[0].datums)
        );
        let top = on(0, Item::Face(plane(&imp.built[0].body, 2, 3.0)));
        assert_eq!(back.items, [top]);

        // With the bodies alone the datum has nothing to be on, which is listed.
        let bare = on_bodies(&read, &imp.built);
        assert!(bare.parts[0].pmi.datums.is_empty());
        let geometry = FileItem::Geometry(item.entity);
        assert_eq!(bare.parts[0].left, [(Record::Datum(0), geometry)]);
    }
}

fn segment() -> Curve {
    Curve::Line(Line::through(Point3::ORIGIN, Point3::new(3.0, 4.0, 0.0)).unwrap())
}

fn ring() -> Curve {
    Curve::Circle(Circle::new(at([3.0, 6.0, 0.0]), mm(2.0), Sense::Forward).unwrap())
}

fn spline() -> Curve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0; 3], [1.0, 2.0, 3.0], [6.0, 2.0, 4.0]];
    let weights = Some(vec![1.0, 0.5, 1.0]);
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()))
}

fn member<'a>(name: &'a str, curve: &'a Curve, high: f64) -> CurveUse<'a> {
    CurveUse {
        name,
        curve,
        range: Extent1d::new(0.0, high).unwrap(),
        reversed: false,
    }
}

/// Every kind of item a part has of its own, under every kind of record, alone and beside faces
/// and edges. The file states no area or length for them, nor a length without them.
#[test]
fn every_item_of_the_part_carries_every_kind_of_record() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let (segment, ring, spline) = (segment(), ring(), spline());
    let top = on(0, Item::Face(plane(&b, 2, 3.0)));
    let rim = on(0, Item::Edge(edge(&b, |p| p[1] == 0.0 && p[2] == 0.0)));
    let whole = On::of_part(Item::Curves(1));
    let line = |name: &str, items: Vec<On>| {
        let kind = ToleranceKind::LineProfile;
        tol(kind, name, 0.1, Zone::Width, None, vec![], items)
    };
    let placed = |id: &str, on: Vec<On>| Target {
        datum: "D".into(),
        id: id.into(),
        kind: TargetKind::Placed {
            shape: TargetShape::Point,
            at: at([2.0, 3.0, 2.0]),
            on,
            movable: None,
        },
    };
    let distance = Measured::Distance {
        location: Location::Linear,
        from: vec![construction(0)],
        to: vec![top.clone()],
    };
    let pmi = Pmi {
        datums: vec![
            datum("A", vec![construction(0)]),
            datum("B", vec![construction(1)]),
            datum("C", vec![top.clone(), construction(0)]),
        ],
        dimensions: vec![
            dim(distance, 1.0, None, None, None),
            dim(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![curve(1, 0)],
                },
                4.0,
                None,
                None,
                None,
            ),
        ],
        tolerances: vec![
            parallel("F1", "A", vec![top.clone(), construction(0)]),
            line("F2", vec![curve(0, 0)]),
            line("F3", vec![curve(1, 1)]),
            line("F4", vec![whole.clone()]),
            line("F5", vec![rim.clone(), curve(0, 0)]),
            line("F6", vec![rim.clone(), construction(1)]),
        ],
        targets: vec![
            placed("1", vec![construction(2)]),
            placed("2", vec![top.clone(), curve(1, 0)]),
        ],
        on_targets: vec!["D".into()],
        notes: vec![Note::new(
            "drill first",
            NoteOn::Items(vec![construction(2)]),
        )],
        ..Pmi::default()
    };
    let part = Part {
        name: "plate",
        bodies: vec![Body::new("plate", &b)],
        construction: vec![offset(2.0), drill(), pin_point()],
        curves: vec![
            CurveSet {
                name: "guide",
                curves: vec![member("edge", &segment, 1.0)],
            },
            CurveSet {
                name: "tool",
                curves: vec![member("ring", &ring, TAU), member("path", &spline, 1.0)],
            },
        ],
        pmi: pmi.clone(),
        ..Part::default()
    };
    for edition in [Second, Fourth] {
        let opts = WriteOptions::default().in_edition(edition);
        let w = run(|cx| write(std::slice::from_ref(&part), 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        let (ex, imp) = read_back(&text(w));
        assert_eq!(imp.read.products.construction.len(), 3);
        assert_eq!(imp.curves.len(), 2);
        let sets: BTreeSet<u64> = imp
            .read
            .products
            .curves
            .iter()
            .map(|s| s.representation)
            .collect();
        let [wire] = sets.into_iter().collect::<Vec<_>>()[..] else {
            panic!("one representation of the curves")
        };
        let ring = imp.curves[1].curves[0].entity;
        assert_eq!(usages(&ex, ring).len(), 2, "a size and a target");
        assert!(usages(&ex, ring).iter().all(|u| u.1 == wire));

        let read = read_pmi(&ex);
        assert_eq!((read.skipped.len(), read.partial.len()), (0, 0), "{read:?}");
        let mut got = as_listed(&read, &imp).parts.remove(0);
        assert_eq!(got.left, []);
        // The faces and the edge are the import's own.
        let body = &imp.built[0].body;
        let own = [
            (on(0, Item::Face(plane(body, 2, 3.0))), top.clone()),
            (
                on(0, Item::Edge(edge(body, |p| p[1] == 0.0 && p[2] == 0.0))),
                rim.clone(),
            ),
        ];
        let given = |o: &On| {
            let own = own.iter().find(|(from, _)| from == o);
            Ok::<_, ()>(vec![own.map_or_else(|| o.clone(), |(_, to)| to.clone())])
        };
        got.pmi = got.pmi.map(given).0;
        let sorted = |items: &[On]| {
            let mut items = items.to_vec();
            items.sort_unstable();
            items
        };
        for (g, w) in got.pmi.datums.iter().zip(&pmi.datums) {
            assert_eq!(
                (&g.letters, sorted(&g.items)),
                (&w.letters, sorted(&w.items))
            );
        }
        assert_eq!(got.pmi.datums.len(), pmi.datums.len());
        let measured =
            |p: &Pmi<On>| -> Vec<_> { p.dimensions.iter().map(|d| d.measured.clone()).collect() };
        assert_eq!(measured(&got.pmi), measured(&pmi));
        let toleranced = |p: &Pmi<On>| -> Vec<_> {
            let one = |t: &Tolerance<On>| (t.name.clone(), sorted(&t.items));
            p.tolerances.iter().map(one).collect()
        };
        assert_eq!(toleranced(&got.pmi), toleranced(&pmi));
        assert_eq!(got.pmi.targets, pmi.targets);
        assert_eq!(got.pmi.on_targets, pmi.on_targets);
        assert_eq!(got.pmi.notes, pmi.notes);

        let stated = elements::stated(&ex).stated;
        let figures = |name: &str| {
            let of = |r: &scx_p21::exchange::Record| {
                r.params.first().and_then(Param::as_str) == Some(name)
            };
            let mut all = ex.instances().filter(|(_, e)| e.records().iter().any(of));
            let id = all.next().unwrap().0;
            let of = stated.iter().find(|f| f.entity == id).unwrap();
            (of.area, of.length)
        };
        let near = |got: Option<f64>, want: f64| close(got.unwrap(), want, 1e-9);
        near(figures("F1").0, 80.0);
        for name in ["F2", "F3", "F4", "F5"] {
            assert_eq!(figures(name), (None, None), "{name}");
        }
        near(figures("F6").1, 10.0);
    }
}

/// A part without a body has its datum all the same.
#[test]
fn a_part_of_construction_geometry_alone_has_pmi_on_it() {
    let part = Part {
        name: "frame",
        construction: vec![offset(2.0), offset(5.0)],
        pmi: Pmi {
            datums: vec![datum("A", vec![construction(0)])],
            tolerances: vec![parallel("F1", "A", vec![construction(1)])],
            ..Pmi::default()
        },
        ..Part::default()
    };
    let opts = WriteOptions::default();
    let w = run(|cx| write(std::slice::from_ref(&part), 0, &opts, cx)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let (ex, imp) = read_back(&text(w));
    let got = as_listed(&read_pmi(&ex), &imp).parts.remove(0);
    assert_eq!(got.left, []);
    assert_eq!(got.pmi.datums, part.pmi.datums);
    assert_eq!(got.pmi.tolerances[0].items, [construction(1)]);
}

/// The plane taken away, and each kind of item past the end of its list: the plan and the file
/// name what was on it and the tolerance that rests on that, and what does not rest on it stays.
/// Asked to refuse, neither begins a file.
#[test]
fn what_is_on_an_item_that_is_gone_is_named_with_all_that_rests_on_it() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let segment = segment();
    let gone = [
        (construction(0), "construction item 0 was not written"),
        (construction(7), "construction item 7 was not written"),
        (On::of_part(Item::Curves(1)), "curve set 1 was not written"),
        (curve(0, 1), "curve 1 of curve set 0 was not written"),
        (curve(1, 0), "curve 0 of curve set 1 was not written"),
    ];
    for (item, words) in gone {
        let mut pmi = over_the_plane(&b);
        pmi.datums = vec![datum("A", vec![item.clone()])];
        let flat = ToleranceKind::Flatness;
        let top = pmi.tolerances[0].items.clone();
        let alone = tol(flat, "F2", 0.1, Zone::Width, None, vec![], top);
        pmi.tolerances.push(alone);
        let part = Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            curves: vec![CurveSet {
                name: "guide",
                curves: vec![member("edge", &segment, 1.0)],
            }],
            pmi,
            ..Part::default()
        };
        let parts = [part];
        let cause = PmiCause::NotWritten { item: item.clone() };
        assert_eq!(cause.to_string(), words);
        let lost = PmiCause::DatumLeftOut {
            letters: "A".into(),
        };
        let left = |record, cause| (0, Omitted::Pmi { record, cause });
        let want = [
            left(Record::Datum(0), cause.clone()),
            left(Record::Tolerance(0), lost),
        ];
        let opts = WriteOptions::default();
        assert_eq!(run(|cx| plan(&parts, 0, &opts, cx)).unwrap().omitted, want);
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(w.omitted, want);
        let (ex, _) = read_back(&text(w));
        let got = read_pmi(&ex).parts.remove(0).pmi;
        let names: Vec<_> = got.tolerances.iter().map(|t| t.name.as_str()).collect();
        assert_eq!((got.datums.len(), &names[..]), (0, &["F2"][..]));

        let refusal = WriteError::Pmi {
            part: 0,
            record: Record::Datum(0),
            cause,
        };
        let strict = WriteOptions::default().refusing_unwritable();
        assert_eq!(run(|cx| plan(&parts, 0, &strict, cx)).unwrap_err(), refusal);
        assert_eq!(
            run(|cx| write(&parts, 0, &strict, cx)).unwrap_err(),
            refusal
        );
    }
}

/// An item of the part is of no body, whatever its number: one given with a body's number is the
/// same, and one of a body given as the part's own is not of the first body.
#[test]
fn an_item_of_the_part_is_of_no_body() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let part = |pmi| Part {
        name: "plate",
        bodies: vec![Body::new("plate", &b)],
        construction: vec![offset(2.0)],
        pmi,
        ..Part::default()
    };
    let opts = WriteOptions::default();
    let mut files = vec![];
    for item in [construction(0), on(0, Item::Construction(0))] {
        let mut pmi = over_the_plane(&b);
        pmi.datums = vec![datum("A", vec![item])];
        let w = run(|cx| write(&[part(pmi)], 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        files.push(w.into_parts().0.exchange);
    }
    assert_eq!(files[0], files[1]);

    let face = On::of_part(Item::Face(plane(&b, 2, 0.0)));
    let pmi = Pmi {
        datums: vec![datum("A", vec![face.clone()])],
        ..Pmi::default()
    };
    let w = run(|cx| write(&[part(pmi)], 0, &opts, cx)).unwrap();
    let cause = PmiCause::NotWritten { item: face };
    let record = Record::Datum(0);
    let left = Omitted::Pmi { record, cause };
    let all = Omitted::WholePmi { records: 1 };
    assert_eq!(w.omitted, [(0, all), (0, left)]);
}

/// In a file for each part the plane, its datum and the tolerance are in the part's own.
#[test]
fn the_datum_goes_with_its_part_into_a_file_of_its_own() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let parts = [
        Part {
            name: "pair",
            construction: vec![offset(9.0)],
            children: vec![Child::new(1, at([0.0; 3]))],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            construction: vec![offset(2.0)],
            pmi: over_the_plane(&b),
            ..Part::default()
        },
    ];
    let names = FileNames::of_parts("pair.stp", &parts);
    let opts = WriteOptions::default();
    let mut files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    let (top, _) = read_back(&text(files.structure));
    assert!(read_pmi(&top).parts.is_empty());
    let leaf = files.parts.pop().unwrap().written;
    assert!(leaf.omitted.is_empty(), "{:?}", leaf.omitted);
    let (ex, imp) = read_back(&text(leaf));
    let got = as_listed(&read_pmi(&ex), &imp).parts.remove(0);
    assert_eq!(got.pmi.datums, [datum("A", vec![construction(0)])]);
    let item = imp.read.products.construction[0].entity;
    let (origin, ..) = placement(&ex, rid(&get(&ex, item).params()[1]));
    assert_eq!(origin, [0.0, 0.0, 2.0]);
}

/// Which item a file's `on` means, by where it is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Where {
    Point(V),
    /// The two ends of a curve.
    Ends(V, V),
    /// The origin and the normal.
    Plane(V, V),
}

/// A curve of a set: its name, itself and its piece.
type Member = (String, Curve, Extent1d);

/// A file's construction geometry and curves as lists for a write, with the places of the entities.
struct Lists {
    planes: Vec<(String, Frame)>,
    points: Vec<(String, Point3)>,
    sets: Vec<(String, Vec<Member>)>,
    places: BTreeMap<u64, Vec<On>>,
}

impl Lists {
    /// Of the file's one part: its construction planes and the curves and points of its sets.
    fn of(ex: &Exchange, imp: &Import) -> Self {
        let mut out = Self {
            planes: vec![],
            points: vec![],
            sets: vec![],
            places: BTreeMap::new(),
        };
        let mut points = vec![];
        for item in &imp.read.products.construction {
            let e = get(ex, item.entity);
            if e.name() == "CARTESIAN_POINT" {
                let point = Point3::from(coords(ex, item.entity));
                points.push((item.entity, item.name.clone(), point));
                continue;
            }
            assert_eq!(e.name(), "PLANE");
            let (o, z, x) = placement(ex, rid(&e.params()[1]));
            let place = construction(out.planes.len());
            out.places.insert(item.entity, vec![place]);
            out.planes.push((item.name.clone(), frame(o, z, x)));
        }
        for set in &imp.curves {
            assert_eq!(set.left_out, []);
            let k = out.sets.len();
            let mut curves = vec![];
            for c in &set.curves {
                let places = c.pieces.iter().map(|piece| {
                    curves.push((c.name.clone(), piece.curve.clone(), piece.range));
                    curve(k, curves.len() - 1)
                });
                let places = places.collect();
                out.places.insert(c.entity, places);
            }
            // A point goes into the construction geometry, after the planes.
            for p in &set.points {
                points.push((p.entity, p.name.clone(), p.point));
            }
            if !curves.is_empty() {
                out.places
                    .insert(set.entity, vec![On::of_part(Item::Curves(k))]);
                out.sets.push((set.name.clone(), curves));
            }
        }
        for (entity, name, point) in points {
            let place = construction(out.planes.len() + out.points.len());
            out.places.insert(entity, vec![place]);
            out.points.push((name, point));
        }
        out
    }

    fn construction(&self) -> Vec<Construction<'_>> {
        let planes = self.planes.iter().map(|(name, frame)| Construction::Plane {
            name,
            frame: *frame,
        });
        let points = self
            .points
            .iter()
            .map(|(name, position)| Construction::Point {
                name,
                position: *position,
            });
        planes.chain(points).collect()
    }

    fn curves(&self) -> Vec<CurveSet<'_>> {
        let sets = self.sets.iter().map(|(name, curves)| {
            let curves = curves.iter().map(|(name, curve, range)| CurveUse {
                name,
                curve,
                range: *range,
                reversed: false,
            });
            CurveSet {
                name,
                curves: curves.collect(),
            }
        });
        sets.collect()
    }

    /// Where the item `on` of the part is.
    fn is_at(&self, on: &On) -> Option<Where> {
        match on.item {
            Item::Construction(k) if k < self.planes.len() => {
                let f = &self.planes[k].1;
                Some(Where::Plane(f.origin().to_array(), f.z().to_array()))
            }
            Item::Construction(k) => {
                let p = self.points[k - self.planes.len()].1;
                Some(Where::Point(p.to_array()))
            }
            Item::Curve { set, curve } => {
                let (_, c, range) = &self.sets[set].1[curve];
                let at = |t| c.point(t).to_array();
                Some(Where::Ends(at(range.min()), at(range.max())))
            }
            _ => None,
        }
    }

    /// The part's PMI in `ex` on the bodies and these lists, and what is left out.
    fn pmi(&self, ex: &Exchange, imp: &Import) -> (Pmi<On>, Vec<(Record, FileItem)>) {
        let read = read_pmi(ex);
        let on = on_items(&read, &imp.built, |_, id| {
            self.places.get(&id).cloned().unwrap_or_default()
        });
        let mut parts = on.parts;
        assert_eq!(parts.len(), 1);
        let part = parts.remove(0);
        (part.pmi, part.left)
    }
}

/// Each record of `pmi` with where its items of the part are, for the records that have some.
fn places(pmi: &Pmi<On>, lists: &Lists) -> Vec<(String, Vec<Where>)> {
    let of =
        |items: &[On]| -> Vec<Where> { items.iter().filter_map(|on| lists.is_at(on)).collect() };
    let mut out: Vec<(String, Vec<Where>)> = vec![];
    for d in &pmi.datums {
        out.push((format!("datum {}", d.letters), of(&d.items)));
    }
    for d in &pmi.dimensions {
        let items = match &d.measured {
            Measured::Size { items, .. } => of(items),
            Measured::Pattern { features, .. } => of(&features.concat()),
            Measured::Distance { from, to, .. } => [of(from), of(to)].concat(),
            _ => vec![],
        };
        out.push((format!("dimension {:?}", d.value), items));
    }
    for t in &pmi.tolerances {
        out.push((format!("tolerance {} {}", t.name, t.value_mm), of(&t.items)));
    }
    for t in &pmi.targets {
        let items = match &t.kind {
            TargetKind::Placed { on, .. } => on,
            TargetKind::Area(items) | TargetKind::Curve(items) => items,
        };
        out.push((format!("target {}{}", t.datum, t.id), of(items)));
    }
    out.retain(|(_, items)| !items.is_empty());
    out
}

fn same_places(got: &[(String, Vec<Where>)], want: &[(String, Vec<Where>)]) {
    let names = |all: &[(String, Vec<Where>)]| -> Vec<String> {
        all.iter().map(|(name, _)| name.clone()).collect()
    };
    assert_eq!(names(got), names(want));
    let near = |a: V, b: V| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-6);
    for ((name, got), (_, want)) in got.iter().zip(want) {
        assert_eq!(got.len(), want.len(), "{name}");
        for (g, w) in got.iter().zip(want) {
            let same = match (*g, *w) {
                (Where::Point(a), Where::Point(b)) => near(a, b),
                (Where::Ends(a, b), Where::Ends(c, d)) => near(a, c) && near(b, d),
                (Where::Plane(a, b), Where::Plane(c, d)) => near(a, c) && near(b, d),
                _ => false,
            };
            assert!(same, "{name}: {g:?} against {w:?}");
        }
    }
}

/// `ex` with its bodies, construction geometry, curves and PMI written and read again, with
/// nothing left out on either way. Gives where the items of the part under the records were.
fn there_and_back(ex: &Exchange) -> Vec<(String, Vec<Where>)> {
    let imp = run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap();
    let lists = Lists::of(ex, &imp);
    let (pmi, left) = lists.pmi(ex, &imp);
    assert_eq!(left, []);
    let before = places(&pmi, &lists);
    let part = Part {
        name: "part",
        bodies: imp
            .built
            .iter()
            .map(|b| Body::new(&b.name, &b.body))
            .collect(),
        construction: lists.construction(),
        curves: lists.curves(),
        pmi: pmi.clone(),
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = parse(&text(w)).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let lists = Lists::of(&ex, &imp);
    let (again, left) = lists.pmi(&ex, &imp);
    assert_eq!(left, []);
    let count = |p: &Pmi<On>| {
        [
            p.datums.len(),
            p.dimensions.len(),
            p.tolerances.len(),
            p.targets.len(),
            p.on_targets.len(),
        ]
    };
    assert_eq!(count(&again), count(&pmi));
    same_places(&places(&again, &lists), &before);
    before
}

/// A file whose curve set has a point beside its curve, each with a record: single members, as
/// files name them more often than a whole set. Read, written and read again the records are on the
/// same places, the point then an item of the construction geometry.
#[test]
fn records_on_one_curve_and_one_point_of_a_set_come_through_a_file() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let segment = segment();
    let kind = TargetKind::Placed {
        shape: TargetShape::Point,
        at: at([2.0, 3.0, 2.0]),
        on: vec![curve(0, 1)],
        movable: None,
    };
    let target = Target {
        datum: "D".into(),
        id: "1".into(),
        kind,
    };
    let line = ToleranceKind::LineProfile;
    let on_curve = vec![curve(0, 0)];
    let part = Part {
        name: "plate",
        bodies: vec![Body::new("plate", &b)],
        curves: vec![CurveSet {
            name: "wire",
            curves: vec![
                member("edge", &segment, 1.0),
                member("other", &segment, 0.5),
            ],
        }],
        pmi: Pmi {
            tolerances: vec![tol(line, "F1", 0.1, Zone::Width, None, vec![], on_curve)],
            targets: vec![target],
            on_targets: vec!["D".into()],
            ..Pmi::default()
        },
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    // The set's second curve becomes a point, under the same number.
    let text = text(w);
    let (_, imp) = read_back(&text);
    let other = imp.curves[0].curves[1].entity;
    let lines = text.lines().map(|l| {
        if l.starts_with(&format!("#{other}=")) {
            format!("#{other}=CARTESIAN_POINT('Isolated Point 74',(2.,3.,2.));\n")
        } else {
            format!("{l}\n")
        }
    });
    let ex = parse(&lines.collect::<String>()).unwrap().exchange;
    let ends = Where::Ends([0.0; 3], [3.0, 4.0, 0.0]);
    let point = Where::Point([2.0, 3.0, 2.0]);
    let want = [
        ("tolerance F1 0.1".to_owned(), vec![ends]),
        ("target D1".to_owned(), vec![point]),
    ];
    same_places(&there_and_back(&ex), &want);
}

/// The two files of the corpus with records on single points and curves of a set: 8 datum targets
/// in one, two dimensions and two tolerances in the other.
#[test]
fn the_nist_files_with_records_on_free_points_and_curves_come_back() {
    let Some(dir) = nist_dir() else {
        return;
    };
    let files = [
        ("nist_ctc_02_asme1_ap242-e2.stp", [0, 0, 8]),
        ("nist_stc_09_asme1_ap242-e3.stp", [2, 2, 0]),
    ];
    for (file, want) in files {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        let there = there_and_back(&parse(&text).unwrap().exchange);
        let of = |kind: &str| {
            there
                .iter()
                .filter(|(name, _)| name.starts_with(kind))
                .count()
        };
        assert_eq!(
            ["dimension", "tolerance", "target"].map(of),
            want,
            "{file}: {there:?}"
        );
    }
}
