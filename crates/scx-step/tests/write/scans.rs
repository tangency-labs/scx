// Written for solidcorex. Apache-2.0.
//! Scans stay in local millimetres. Only the product tree places them.

use scx_p21::protocol::{
    Ap242Edition::{First, Fourth, Second, Third},
    Protocol, of_exchange,
};
use scx_step::tessellated::{Counted, MeshKind, TessellatedError};
use scx_step::write::{
    Element, FileNames, Need, Scan, ScanCause, ScanChannel, Scanner, plan, plan_files, write_files,
};

use super::*;

fn points() -> Vec<Point3> {
    vec![
        Point3::ORIGIN,
        Point3::new(3., 0., 0.),
        Point3::new(0., 4., 0.),
    ]
}

fn assembly<'a>(body: &'a Brep, placements: &[Frame]) -> [Part<'a>; 3] {
    let mut children = vec![Child::new(2, at([0.; 3]))];
    children.extend(placements.iter().map(|&p| Child::new(1, p)));
    [
        Part {
            name: "Pair",
            children,
            ..Part::default()
        },
        Part {
            name: "Scan",
            ..Part::default()
        },
        Part {
            name: "Design",
            bodies: vec![Body::new("Box", body)],
            ..Part::default()
        },
    ]
}

fn only_box(imp: &Import) {
    assert!(imp.unbuilt.is_empty());
    assert_eq!(imp.built.len(), 1);
    assert_eq!(imp.built[0].name, "Box");
    close(measure(&imp.built[0].body).0, 30., 1e-9);
}

#[test]
fn two_placements_share_one_local_dataset_beside_the_solid() {
    let body = block([0.; 3], [2., 3., 5.]);
    let opts = WriteOptions::default().with_scans([Scan::new("skin", 1, points())], 3);
    let a = at([20., 0., 0.]);
    let b = at([30., 0., 0.]);
    let turned = frame([30., 0., 0.], [0., 0., 1.], [0., 1., 0.]);
    for (placements, want) in [
        ([a, a], [[23., 0., 0.], [23., 0., 0.]]),
        ([a, b], [[23., 0., 0.], [33., 0., 0.]]),
        ([b, a], [[33., 0., 0.], [23., 0., 0.]]),
        ([a, turned], [[23., 0., 0.], [30., 3., 0.]]),
    ] {
        let parts = assembly(&body, &placements);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let need = Need {
            element: Element::Scan { scan: 0 },
            first: Second,
        };
        assert_eq!(preview.edition, Second);
        assert_eq!(preview.needing, [need]);
        assert!(preview.omitted.is_empty());
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(w.needing, [need]);
        assert!(w.omitted.is_empty());
        assert_eq!(w.validation.len(), 1);
        assert!(w.meshes.is_empty() && w.mesh_validation.is_empty());
        let [(0, id)] = w.scans[..] else {
            panic!("{:?}", w.scans)
        };
        let (ex, imp) = read_back(&w.into_parts().0.text);
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(Second)));
        only_box(&imp);
        let [cloud] = &imp.meshes[..] else {
            panic!("{:?}", imp.meshes)
        };
        assert_eq!(cloud.entity, id);
        assert_eq!(cloud.kind, MeshKind::PointCloud);
        assert_eq!(cloud.name, "skin");
        let m = cloud.mesh.as_ref().unwrap();
        assert_eq!(m.positions, points());
        assert!(m.triangles.is_empty() && m.faces.is_empty());
        let world: Vec<_> = imp
            .read
            .products
            .placements_of_mesh(id)
            .map(|p| p.world.placed().unwrap().apply(m.positions[1]).to_array())
            .collect();
        assert_eq!(world, want);

        // AP242 restricts the representation to scanned data items and a unit context.
        let rep = ex.get(cloud.representation).unwrap();
        let args = rep.record("SCAN_DATA_SHAPE_REPRESENTATION").unwrap();
        assert_eq!(args[1].as_list().unwrap(), [Param::Ref(id)]);
        assert!(
            ex.get(args[2].as_ref_id().unwrap())
                .unwrap()
                .has("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        );
        let item = ex.get(id).unwrap().record("POINT_CLOUD_DATASET").unwrap();
        let rows: Vec<_> = points()
            .iter()
            .map(|p| Param::List(p.to_array().map(Param::Real).to_vec()))
            .collect();
        assert_eq!(item, [Param::Str("skin".into()), Param::List(rows)]);
    }
}

#[test]
fn point_groups_keep_their_order_and_share_one_limit() {
    let parts = [Part::default()];
    let mut reversed = points();
    reversed.reverse();
    let scans = [
        Scan::new("one", 0, points()),
        Scan::new("two", 0, reversed.clone()),
    ];
    let mut opts = WriteOptions::default().with_scans(scans, 5);
    for err in [
        run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(),
    ] {
        assert!(matches!(
            err,
            WriteError::Scan {
                scan: 1,
                cause: ScanCause::TooMany { count: 3, left: 2 }
            }
        ));
    }
    opts.max_scan_points = 6;
    assert!(matches!(
        run(|cx| write(&parts, 0, &opts.clone().in_edition(First), cx)),
        Err(WriteError::Scan {
            scan: 0,
            cause: ScanCause::Edition { first: Second }
        })
    ));
    for edition in [Second, Third, Fourth] {
        let options = opts.clone().in_edition(edition);
        let w = run(|cx| write(&parts, 0, &options, cx)).unwrap();
        assert!(w.validation.is_empty());
        let (ex, imp) = read_back(&w.into_parts().0.text);
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
        assert!(imp.built.is_empty() && imp.read.bodies.is_empty());
        assert_eq!(imp.read.products.meshes.len(), 2);
        let [one, two] = &imp.meshes[..] else {
            panic!("{:?}", imp.meshes)
        };
        assert_eq!(one.mesh.as_ref().unwrap().positions, points());
        assert_eq!(two.mesh.as_ref().unwrap().positions, reversed);
        assert_ne!(one.entity, two.entity);
        assert_eq!(one.representation, two.representation);
        let limit = ReadOptions::default().limiting_scan_points(5);
        let cut = run(|cx| import(&ex, &limit, cx)).unwrap();
        assert!(cut.meshes[0].mesh.is_ok());
        assert!(matches!(cut.meshes[1].mesh, Err(TessellatedError::TooMany {
            entity, what: Counted::Points, count: 3, left: 2
        }) if entity == two.entity));
    }
}

#[test]
fn edition_one_reports_the_scan_but_keeps_the_solid_or_refuses_both() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([30., 0., 0.])]);
    let opts = WriteOptions::default()
        .with_scans([Scan::new("skin", 1, points())], 3)
        .in_edition(First);
    let cause = ScanCause::Edition { first: Second };
    let omitted = [(1, Omitted::Scan { scan: 0, cause })];
    let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(preview.edition, First);
    assert_eq!(preview.omitted, omitted);
    assert!(preview.needing.is_empty());
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, omitted);
    assert!(w.needing.is_empty() && w.scans.is_empty());
    let (ex, imp) = read_back(&w.into_parts().0.text);
    assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(First)));
    assert!(
        !ex.instances()
            .any(|(_, e)| e.has("POINT_CLOUD_DATASET") || e.has("SCAN_DATA_SHAPE_REPRESENTATION"))
    );
    assert!(imp.meshes.is_empty());
    only_box(&imp);

    let strict = opts.refusing_unwritable();
    for err in [
        run(|cx| plan(&parts, 0, &strict, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &strict, cx)).unwrap_err(),
    ] {
        assert!(matches!(err, WriteError::Scan { scan: 0, cause: c } if c == cause));
    }
}

#[test]
fn a_fault_identifies_the_dataset_even_where_the_edition_cannot_hold_it() {
    for (part, samples, want) in [
        (1, points(), ScanCause::NotAPart),
        (0, vec![], ScanCause::Empty),
        (
            0,
            vec![Point3::ORIGIN, Point3::new(0., f64::NAN, 1.)],
            ScanCause::Coordinate { point: 1 },
        ),
        (
            0,
            vec![Point3::new(-1e9, 0., 0.)],
            ScanCause::Coordinate { point: 0 },
        ),
    ] {
        let scans = [
            Scan::new("one", 0, points()),
            Scan::new("two", part, samples),
        ];
        let opts = WriteOptions::default()
            .with_scans(scans, 6)
            .in_edition(First);
        let err = run(|cx| write(&[Part::default()], 0, &opts, cx)).unwrap_err();
        assert!(matches!(err, WriteError::Scan { scan: 1, cause } if cause == want));
    }
}

#[test]
fn splitting_files_keeps_the_original_indices_and_does_not_reset_the_budget() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.])]);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let scans = [Scan::new("one", 1, points()), Scan::new("two", 2, points())];
    let mut opts = WriteOptions::default().with_scans(scans, 5);
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &opts, cx)),
        Err(WriteError::Scan {
            scan: 1,
            cause: ScanCause::TooMany { left: 2, .. }
        })
    ));
    opts.max_scan_points = 6;
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(matches!(files.structure.scans[..], [(0, _)]));
    assert!(matches!(files.parts[0].written.scans[..], [(1, _)]));
    let preview = run(|cx| plan_files(&parts, 0, &names, &opts.in_edition(First), cx)).unwrap();
    assert!(matches!(
        preview.structure.omitted[..],
        [(1, Omitted::Scan { scan: 0, .. })]
    ));
    assert!(matches!(
        preview.parts[0].plan.omitted[..],
        [(0, Omitted::Scan { scan: 1, .. })]
    ));
}

/// Scans alone are a file, split or not, as [`write`] has it: the structure file holds them.
#[test]
fn scans_alone_are_a_file_also_with_a_file_for_each_part() {
    let parts = [
        Part {
            name: "Survey",
            children: vec![
                Child::new(1, at([20., 0., 0.])),
                Child::new(1, at([30., 0., 0.])),
            ],
            ..Part::default()
        },
        Part {
            name: "Scan",
            ..Part::default()
        },
        Part::default(),
    ];
    let names = FileNames::of_parts("survey.stp", &parts);
    let scan = |part| WriteOptions::default().with_scans([Scan::new("skin", part, points())], 3);
    let files = run(|cx| write_files(&parts, 0, &names, &scan(1), cx)).unwrap();
    assert!(files.parts.is_empty());
    let (_, imp) = read_back(&files.structure.into_parts().0.text);
    assert!(imp.built.is_empty() && imp.unbuilt.is_empty());
    let [cloud] = &imp.meshes[..] else {
        panic!("{:?}", imp.meshes)
    };
    assert_eq!(cloud.mesh.as_ref().unwrap().positions, points());
    let places = imp.read.products.placements_of_mesh(cloud.entity);
    assert_eq!(places.count(), 2);
    // The third part is in no place, and there is no fourth.
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &scan(2), cx)),
        Err(WriteError::Nothing)
    ));
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &scan(3), cx)),
        Err(WriteError::Scan {
            scan: 0,
            cause: ScanCause::NotAPart
        })
    ));
}

/// Edition 1 keeps what else there is: a wire, or a plane, is geometry too.
#[test]
fn edition_one_keeps_free_geometry_beside_a_scan_it_cannot_hold() {
    let line = scx_curve::Curve::Line(
        scx_curve::Line::through(Point3::ORIGIN, Point3::new(3., 4., 0.)).unwrap(),
    );
    let plane = scx_step::write::Construction::Plane {
        name: "level",
        frame: at([0., 0., 1.]),
    };
    let wire = scx_step::write::CurveSet {
        name: "path",
        curves: vec![scx_step::write::CurveUse {
            name: "",
            curve: &line,
            range: scx_num::extent1d::Extent1d::new(0., 1.).unwrap(),
            reversed: false,
        }],
    };
    let opts = WriteOptions::default()
        .with_scans([Scan::new("skin", 0, points())], 3)
        .in_edition(First);
    for (construction, curves) in [(vec![plane], vec![]), (vec![], vec![wire])] {
        let part = Part {
            construction,
            curves,
            ..Part::default()
        };
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        assert!(matches!(
            w.omitted[..],
            [(0, Omitted::Scan { scan: 0, .. })]
        ));
        let (_, imp) = read_back(&w.into_parts().0.text);
        assert!(imp.meshes.is_empty());
        assert_eq!(imp.curves.len() + imp.read.products.construction.len(), 1);
    }
}

#[test]
fn a_stop_ends_the_scans() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().with_scans([Scan::new("skin", 0, points())], 3);
    let parts = [Part::default()];
    let names = FileNames::of_parts("scans.stp", &parts);
    // Heard before the samples are looked at too, and before a scan that is of no part.
    let bad = Scan::new("bad", 0, vec![Point3::new(f64::NAN, 0., 0.)]);
    let faulty = WriteOptions::default().with_scans([bad, Scan::new("skin", 9, points())], 4);
    for opts in [opts, faulty] {
        for err in [
            write(&parts, 0, &opts, &mut cx).unwrap_err(),
            plan(&parts, 0, &opts, &mut cx).unwrap_err(),
            write_files(&parts, 0, &names, &opts, &mut cx).unwrap_err(),
            plan_files(&parts, 0, &names, &opts, &mut cx).unwrap_err(),
        ] {
            assert!(matches!(err, WriteError::Cancelled), "{err:?}");
        }
    }
}

fn measured(part: usize) -> Scan {
    let mut scan = Scan::new("skin", part, points());
    scan.normals = Some(vec![Vec3::ZERO, Vec3::X, -Vec3::Y]);
    scan.colours = Some(vec![[0, 0, 0], [255, 7, 0], [3, 5, 129]]);
    scan.intensities = Some(vec![0., 0.25, -2.]);
    scan
}

#[test]
fn reversed_samples_keep_their_readings_in_both_placements() {
    let body = block([0.; 3], [2., 3., 5.]);
    let turned = frame([30., 0., 0.], [0., 0., 1.], [0., 1., 0.]);
    let parts = assembly(&body, &[at([20., 0., 0.]), turned]);
    let mut scan = measured(1);
    for reverse in [false, true] {
        if reverse {
            scan.points.reverse();
            scan.normals.as_mut().unwrap().reverse();
            scan.colours.as_mut().unwrap().reverse();
            scan.intensities.as_mut().unwrap().reverse();
        }
        let opts = WriteOptions::default().with_scans([scan.clone()], 12);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.edition, Second);
        assert!(preview.omitted.is_empty());
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.needing, w.needing);
        assert!(w.omitted.is_empty());
        let [(0, id)] = w.scans[..] else {
            panic!("{:?}", w.scans)
        };
        let (_, imp) = read_back(&w.into_parts().0.text);
        only_box(&imp);
        let [cloud] = &imp.meshes[..] else {
            panic!("{:?}", imp.meshes)
        };
        assert_eq!(cloud.entity, id);
        let mesh = cloud.mesh.as_ref().unwrap();
        let [group] = &mesh.points[..] else {
            panic!("{:?}", mesh.points)
        };
        assert_eq!(mesh.positions, scan.points);
        let samples: Vec<_> = group
            .points
            .iter()
            .enumerate()
            .map(|(i, &point)| {
                (
                    mesh.positions[point as usize],
                    group.normals[i],
                    group.colours[i],
                    group.intensities[i],
                )
            })
            .collect();
        let mut expected = [
            (Point3::ORIGIN, Vec3::ZERO, [0, 0, 0], 0.),
            (Point3::new(3., 0., 0.), Vec3::X, [255, 7, 0], 0.25),
            (Point3::new(0., 4., 0.), -Vec3::Y, [3, 5, 129], -2.),
        ];
        if reverse {
            expected.reverse();
        }
        assert_eq!(samples, expected);
        // Use an end of the list so reversing it also changes the index we look up.
        let (p, n, ..) = samples[if reverse { 0 } else { 2 }];
        let world: Vec<_> = imp
            .read
            .products
            .placements_of_mesh(id)
            .map(|pmt| {
                let at = pmt.world.placed().unwrap();
                (at.apply(p).to_array(), at.apply_vec(n))
            })
            .collect();
        assert_eq!(world, [([20., 4., 0.], -Vec3::Y), ([26., 0., 0.], Vec3::X)]);
    }
}

/// Check the actual Part 21 mapping independently of what the cloud reader accepts.
#[test]
fn each_channel_subset_has_one_dataset_and_no_invented_values() {
    const COLOURS: &str = "POINT_CLOUD_DATASET_WITH_COLOURS";
    const INTENSITIES: &str = "POINT_CLOUD_DATASET_WITH_INTENSITIES";
    const NORMALS: &str = "POINT_CLOUD_DATASET_WITH_NORMALS";
    let parts = [Part::default()];
    for kinds in [
        &[COLOURS][..],
        &[INTENSITIES],
        &[NORMALS],
        &[COLOURS, INTENSITIES],
        &[COLOURS, NORMALS],
        &[INTENSITIES, NORMALS],
        &[COLOURS, INTENSITIES, NORMALS],
    ] {
        let p = Param::List(vec![Param::Real(0.); 3]);
        let xyz = Param::List(vec![p]);
        let name = Param::Str("zero".into());
        let mut scan = Scan::new("zero", 0, vec![Point3::ORIGIN]);
        scan.colours = kinds.contains(&COLOURS).then(|| vec![[0; 3]]);
        scan.intensities = kinds.contains(&INTENSITIES).then(|| vec![0.]);
        scan.normals = kinds.contains(&NORMALS).then(|| vec![Vec3::ZERO]);
        let values = |kind: &str| match kind {
            COLOURS => Param::List(vec![Param::List(vec![Param::Int(0); 3])]),
            INTENSITIES => Param::List(vec![Param::Real(0.)]),
            NORMALS => xyz.clone(),
            _ => unreachable!(),
        };
        for edition in [Second, Third, Fourth] {
            let opts = WriteOptions::default()
                .with_scans([scan.clone()], 1 + kinds.len())
                .in_edition(edition)
                .refusing_unwritable();
            let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
            assert!(w.omitted.is_empty());
            let [(0, id)] = w.scans[..] else {
                panic!("{:?}", w.scans)
            };
            let (ex, imp) = read_back(&w.into_parts().0.text);
            assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
            let entity = ex.get(id).unwrap();
            if let [kind] = kinds {
                assert_eq!(
                    *entity,
                    Instance::simple(*kind, vec![name.clone(), xyz.clone(), values(kind)])
                );
            } else {
                assert!(entity.is_complex());
                assert_eq!(entity.records().len(), kinds.len() + 4);
                assert_eq!(entity.record("GEOMETRIC_REPRESENTATION_ITEM").unwrap(), []);
                assert_eq!(entity.record("SCANNED_DATA_ITEM").unwrap(), []);
                assert_eq!(
                    entity.record("REPRESENTATION_ITEM").unwrap(),
                    std::slice::from_ref(&name)
                );
                assert_eq!(
                    entity.record("POINT_CLOUD_DATASET").unwrap(),
                    std::slice::from_ref(&xyz)
                );
                for kind in kinds {
                    assert_eq!(entity.record(kind).unwrap(), [values(kind)]);
                }
            }
            let [cloud] = &imp.meshes[..] else {
                panic!("{:?}", imp.meshes)
            };
            assert_eq!(cloud.name, "zero");
            let group = &cloud.mesh.as_ref().unwrap().points[0];
            assert_eq!(group.colours, scan.colours.as_deref().unwrap_or_default());
            assert_eq!(group.normals, scan.normals.as_deref().unwrap_or_default());
            assert_eq!(
                group.intensities,
                scan.intensities.as_deref().unwrap_or_default()
            );
        }
    }
}

/// Each of the seven combinations on a scan placed twice, in one file and split into two: the
/// readings come back with their points, large and tiny ones too, and a channel that was not
/// given stays absent.
#[test]
fn every_channel_subset_comes_back_from_shared_places_and_split_files() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.]), at([30., 0., 0.])]);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let mut all = measured(1);
    all.normals = Some(vec![
        Vec3::ZERO,
        Vec3::new(3e200, 0., -4e200),
        Vec3::new(0., 1e-300, 0.),
    ]);
    all.intensities = Some(vec![0., -1e300, 1e-300]);
    let normals = [Vec3::ZERO, Vec3::new(0.6, 0., -0.8), Vec3::Y];
    for subset in 1..8_usize {
        let mut scan = all.clone();
        scan.normals = scan.normals.filter(|_| subset & 1 != 0);
        scan.colours = scan.colours.filter(|_| subset & 2 != 0);
        scan.intensities = scan.intensities.filter(|_| subset & 4 != 0);
        let limit = 3 * (1 + subset.count_ones() as usize);
        let opts = WriteOptions::default().with_scans([scan.clone()], limit);
        let whole = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        let split = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
        for text in [
            whole.into_parts().0.text,
            split.structure.into_parts().0.text,
        ] {
            let ex = parse(&text).unwrap().exchange;
            let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
            let [cloud] = &imp.meshes[..] else {
                panic!("{subset}: {:?}", imp.meshes)
            };
            let places = imp.read.products.placements_of_mesh(cloud.entity);
            assert_eq!(places.count(), 2, "{subset}");
            let mesh = cloud.mesh.as_ref().unwrap();
            assert_eq!(mesh.positions, points(), "{subset}");
            let [group] = &mesh.points[..] else {
                panic!("{subset}: {:?}", mesh.points)
            };
            let want = if subset & 1 != 0 { &normals[..] } else { &[] };
            assert_eq!(group.normals.len(), want.len(), "{subset}");
            for (n, want) in group.normals.iter().zip(want) {
                assert!((*n - *want).length() < 1e-15, "{subset}: {n:?}");
            }
            let colours = scan.colours.as_deref().unwrap_or_default();
            assert_eq!(group.colours, colours, "{subset}");
            let intensities = scan.intensities.as_deref().unwrap_or_default();
            assert_eq!(group.intensities, intensities, "{subset}");
        }
    }
}

fn refused_scan(scan: Scan, cause: ScanCause) {
    let parts = [Part::default()];
    let names = FileNames::of_parts("survey.stp", &parts);
    let opts = WriteOptions::default().with_scans([Scan::new("ok", 0, points()), scan], 15);
    for err in [
        run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap_err(),
        run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap_err(),
    ] {
        assert_eq!(err, WriteError::Scan { scan: 1, cause });
    }
}

#[test]
fn a_present_channel_must_have_exactly_one_value_per_sample() {
    use ScanChannel::{Colours, Intensities, Normals};
    for channel in [Normals, Colours, Intensities] {
        for count in [0, 2, 4] {
            let mut scan = measured(0);
            match channel {
                Normals => scan.normals = Some(vec![Vec3::X; count]),
                Colours => scan.colours = Some(vec![[0; 3]; count]),
                Intensities => scan.intensities = Some(vec![0.; count]),
                _ => unreachable!(),
            }
            refused_scan(
                scan,
                ScanCause::ChannelLength {
                    channel,
                    count,
                    points: 3,
                },
            );
        }
    }
}

#[test]
fn a_non_finite_reading_names_the_channel_and_sample() {
    let mut scan = measured(0);
    scan.normals.as_mut().unwrap()[2] = Vec3::new(1., f64::INFINITY, 0.);
    refused_scan(
        scan,
        ScanCause::ChannelValue {
            channel: ScanChannel::Normals,
            point: 2,
        },
    );
    let mut scan = measured(0);
    scan.intensities.as_mut().unwrap()[1] = f64::NAN;
    refused_scan(
        scan,
        ScanCause::ChannelValue {
            channel: ScanChannel::Intensities,
            point: 1,
        },
    );
}

#[test]
fn the_limit_includes_channels_across_files_but_counts_a_shared_scan_once() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.]), at([30., 0., 0.])]);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let mut second = Scan::new("other", 2, points());
    second.intensities = Some(vec![5., 6., 7.]);
    // The structure file needs 3 points and 9 channel entries. The part needs 3 + 3.
    let mut opts = WriteOptions::default().with_scans([measured(1), second], 17);
    for err in [
        run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| plan_files(&parts, 0, &names, &opts, cx)).unwrap_err(),
        run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap_err(),
    ] {
        assert_eq!(
            err,
            WriteError::Scan {
                scan: 1,
                cause: ScanCause::TooMany { count: 6, left: 5 }
            }
        );
    }
    opts.max_scan_points = 18;
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(matches!(files.structure.scans[..], [(0, _)]));
    let [part] = files.parts.try_into().unwrap();
    assert!(matches!(part.written.scans[..], [(1, _)]));
    let (_, imp) = read_back(&part.written.into_parts().0.text);
    only_box(&imp);
    let group = &imp.meshes[0].mesh.as_ref().unwrap().points[0];
    assert_eq!(group.intensities, [5., 6., 7.]);
    assert!(group.normals.is_empty() && group.colours.is_empty());
    let ex = parse(&files.structure.into_parts().0.text)
        .unwrap()
        .exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let cloud = &imp.meshes[0];
    assert_eq!(
        imp.read.products.placements_of_mesh(cloud.entity).count(),
        2
    );
    let group = &cloud.mesh.as_ref().unwrap().points[0];
    assert_eq!(group.normals[1], Vec3::X);
    assert_eq!(group.colours[1], [255, 7, 0]);
    assert_eq!(group.intensities[1], 0.25);
}

fn scanner() -> Scanner {
    let location = frame([1., 2., 3.], [1., 0., 0.], [0., 0., 1.]);
    let mut device = Scanner::new("left", "device 7", location);
    device.uncertainty = Some(0.125);
    device
}

/// Follow both sets in the emitted model independently of the scan reader.
fn dataset_of(ex: &Exchange, item: u64, scan: &Scan) -> u64 {
    let Some(device) = &scan.scanner else {
        return item;
    };
    let model = get(ex, item).record("SCAN_3D_MODEL").unwrap();
    let [name, properties, datasets] = model else {
        panic!("{model:?}")
    };
    assert_eq!(name.as_str(), Some(scan.name.as_str()));
    let [property] = properties.as_list().unwrap() else {
        panic!("{properties:?}")
    };
    let [dataset] = datasets.as_list().unwrap() else {
        panic!("{datasets:?}")
    };
    let fields = get(ex, rid(property))
        .record("SCANNER_BASIC_PROPERTIES")
        .unwrap();
    let [label, identification, location, uncertainty] = fields else {
        panic!("{fields:?}")
    };
    assert_eq!(label.as_str(), Some(device.name.as_str()));
    assert_eq!(
        identification.as_str(),
        Some(device.identification.as_str())
    );
    assert_eq!(
        *uncertainty,
        device.uncertainty.map_or(Param::Unset, Param::Real)
    );
    assert!(get(ex, rid(location)).has("AXIS2_PLACEMENT_3D"));
    let f = device.location;
    assert_eq!(
        placement(ex, rid(location)),
        (f.origin().to_array(), f.z().to_array(), f.x().to_array())
    );
    rid(dataset)
}

#[test]
fn scanners_stay_with_their_own_samples_when_the_part_moves() {
    let body = block([0.; 3], [2., 3., 5.]);
    let turned = frame([30., 0., 0.], [0., 0., 1.], [0., 1., 0.]);
    let mut a = Scan::new("A", 1, points());
    a.intensities = Some(vec![1., 2., 3.]);
    a.scanner = Some(scanner());
    let mut b = Scan::new("B", 1, points());
    b.intensities = Some(vec![0., 5., 6.]);
    b.scanner = Some(Scanner::new("right", "device 9", at([4., 5., 6.])));
    for (edition, place, world) in [
        (Second, at([20., 0., 0.]), [23., 0., 0.]),
        (Second, turned, [30., 3., 0.]),
        (Third, turned, [30., 3., 0.]),
        (Fourth, turned, [30., 3., 0.]),
    ] {
        let parts = assembly(&body, &[place]);
        let mut scans = [a.clone(), b.clone()];
        if edition == Third {
            scans.reverse();
            for scan in &mut scans {
                scan.points.reverse();
                scan.intensities.as_mut().unwrap().reverse();
            }
        } else if edition == Fourth {
            scans[0].scanner = None;
        }
        let opts = WriteOptions::default()
            .with_scans(scans, 12)
            .in_edition(edition);
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty());
        let items = w.scans.clone();
        assert!(matches!(items[..], [(0, a), (1, b)] if a != b));
        let ex = parse(&w.into_parts().0.text).unwrap().exchange;
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
        let count = |kind| ex.instances().filter(|(_, e)| e.has(kind)).count();
        let devices = if edition == Fourth { 1 } else { 2 };
        assert_eq!(count("SCANNER_BASIC_PROPERTIES"), devices);
        assert_eq!(count("SCAN_3D_MODEL"), devices);
        let (_, rep) = ex
            .instances()
            .find(|(_, e)| e.has("SCAN_DATA_SHAPE_REPRESENTATION"))
            .unwrap();
        let listed = rep.params()[1].as_list().unwrap();
        assert_eq!(listed.len(), 2);
        let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
        only_box(&imp);
        assert_eq!(imp.meshes.len(), 2);
        for (index, item) in items {
            assert!(listed.contains(&Param::Ref(item)));
            let scan = &opts.scans[index];
            let id = dataset_of(&ex, item, scan);
            let dataset = get(&ex, id)
                .record("POINT_CLOUD_DATASET_WITH_INTENSITIES")
                .unwrap();
            assert_eq!(dataset[0].as_str(), Some(scan.name.as_str()));
            let samples: Vec<_> = dataset[1].as_list().unwrap().iter().map(reals).collect();
            let readings: Vec<_> = dataset[2]
                .as_list()
                .unwrap()
                .iter()
                .map(|p| p.as_f64().unwrap())
                .collect();
            assert_eq!(
                samples,
                scan.points.iter().map(|p| p.to_array()).collect::<Vec<_>>()
            );
            assert_eq!(&readings, scan.intensities.as_ref().unwrap());
            let cloud = imp.meshes.iter().find(|m| m.entity == item).unwrap();
            let mesh = cloud.mesh.as_ref().unwrap();
            assert_eq!(mesh.positions, scan.points);
            let [group] = &mesh.points[..] else {
                panic!("{:?}", mesh.points)
            };
            assert_eq!(group.entity, id);
            assert_eq!(group.intensities, readings);
            let positions: Vec<_> = imp
                .read
                .products
                .placements_of_mesh(item)
                .map(|p| {
                    p.world
                        .placed()
                        .unwrap()
                        .apply(mesh.positions[1])
                        .to_array()
                })
                .collect();
            assert_eq!(positions, [world]);
        }
    }
}

#[test]
fn identical_acquisitions_in_a_split_file_keep_distinct_records() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.])]);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let mut scan = measured(2);
    scan.scanner = Some(scanner());
    let opts = WriteOptions::default().with_scans([scan.clone(), scan.clone()], 24);
    let split = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(split.structure.scans.is_empty());
    let [part] = split.parts.try_into().unwrap();
    let [(0, a), (1, b)] = part.written.scans[..] else {
        panic!("{:?}", part.written.scans)
    };
    let ex = parse(&part.written.into_parts().0.text).unwrap().exchange;
    assert_ne!(dataset_of(&ex, a, &scan), dataset_of(&ex, b, &scan));
    assert_ne!(get(&ex, a).params()[1], get(&ex, b).params()[1]);
}

/// What the reader says took each scan, against what was given.
fn same_scanners(imp: &Import, scans: &[(usize, u64)], given: &[Scan]) {
    assert_eq!(imp.meshes.len(), scans.len());
    for &(k, id) in scans {
        let read = imp.meshes.iter().find(|m| m.entity == id).unwrap();
        assert_eq!(read.mesh.as_ref().unwrap().positions, given[k].points);
        let want = given[k].scanner.as_ref().unwrap();
        let [got] = &read.scanners[..] else {
            panic!("scan {k}: {:?}", read.scanners)
        };
        assert_eq!(got.name, want.name);
        assert_eq!(got.identification, want.identification);
        assert_eq!(got.uncertainty, want.uncertainty);
        assert_eq!(got.location.origin(), want.location.origin());
        // The reader makes the three axes square and of length one again.
        for (a, b) in [
            (got.location.x(), want.location.x()),
            (got.location.z(), want.location.z()),
        ] {
            for (a, b) in a.to_array().into_iter().zip(b.to_array()) {
                close(a, b, 4. * f64::EPSILON);
            }
        }
    }
}

#[test]
fn a_scanner_is_read_as_it_was_given_wherever_its_part_stands() {
    let body = block([0.; 3], [2., 3., 5.]);
    let long = "long name ".repeat(20_000);
    let scans: Vec<_> = [
        ("", "", at([0.; 3]), None),
        (
            "it's; #1 \\X2\\ /* no */",
            "Gerät €\u{1F4F7}\n\t\"7\"",
            frame([1., 2., 3.], [1., 0., 0.], [0., 0., 1.]),
            Some(0.125),
        ),
        (
            "tilted",
            &long,
            frame([-1e7, 0.1, 1e-9], [1., 2., 3.], [3., -1., 0.5]),
            Some(1e-12),
        ),
        // The smallest and the largest lengths a number of the file holds.
        (
            &long,
            "down",
            frame([0., 0., -7.], [0., 0., -1.], [0.3, 0.7, 0.]),
            Some(f64::from_bits(1)),
        ),
        ("far", "device", at([4e8, -4e8, 0.]), Some(f64::MAX)),
    ]
    .into_iter()
    .map(|(name, identification, location, uncertainty)| {
        let mut scan = measured(1);
        let mut device = Scanner::new(name, identification, location);
        device.uncertainty = uncertainty;
        scan.scanner = Some(device);
        scan
    })
    .collect();
    let turned = frame([30., 0., 0.], [1., 2., 2.], [0., 1., -1.]);
    let places = [
        vec![at([0.; 3])],
        vec![turned],
        vec![at([20., 0., 0.]), turned],
    ];
    for edition in [Second, Third, Fourth] {
        for places in &places {
            let parts = assembly(&body, places);
            let opts = WriteOptions::default()
                .with_scans(scans.clone(), 60)
                .in_edition(edition);
            let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
            let items = w.scans.clone();
            let (_, imp) = read_back(&w.into_parts().0.text);
            only_box(&imp);
            same_scanners(&imp, &items, &scans);
            for &(_, id) in &items {
                assert_eq!(
                    imp.read.products.placements_of_mesh(id).count(),
                    places.len()
                );
            }

            // A scan of a part without bodies is in the structure file, one beside a body in the
            // file of its part.
            let names = FileNames::of_parts("assembly.stp", &parts);
            for part in [1, 2] {
                let mut opts = opts.clone();
                for scan in &mut opts.scans {
                    scan.part = part;
                }
                let split = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
                let [design] = split.parts.try_into().unwrap();
                let file = if part == 1 {
                    split.structure
                } else {
                    design.written
                };
                let items = file.scans.clone();
                assert_eq!(items.len(), scans.len());
                let ex = parse(&file.into_parts().0.text).unwrap().exchange;
                let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
                same_scanners(&imp, &items, &scans);
            }
        }
    }
}

#[test]
fn scanner_uncertainty_must_be_a_positive_length_when_present() {
    for u in [0., -1., f64::INFINITY, f64::NAN] {
        let mut scan = measured(0);
        let mut device = scanner();
        device.uncertainty = Some(u);
        scan.scanner = Some(device);
        refused_scan(scan, ScanCause::ScannerUncertainty);
    }
}

#[test]
fn edition_one_reports_the_whole_measured_scan_or_refuses_it() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.])]);
    let mut scan = measured(1);
    scan.scanner = Some(scanner());
    let opts = WriteOptions::default()
        .with_scans([scan], 12)
        .in_edition(First);
    let cause = ScanCause::Edition { first: Second };
    let omitted = [(1, Omitted::Scan { scan: 0, cause })];
    let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(preview.omitted, omitted);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, omitted);
    assert!(w.scans.is_empty());
    let text = w.into_parts().0.text;
    assert!(!text.contains("POINT_CLOUD_DATASET"));
    assert!(!text.contains("SCANNER_BASIC_PROPERTIES"));
    assert!(!text.contains("SCAN_3D_MODEL"));
    let (_, imp) = read_back(&text);
    only_box(&imp);
    assert!(imp.meshes.is_empty());
    let strict = opts.refusing_unwritable();
    for err in [
        run(|cx| plan(&parts, 0, &strict, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &strict, cx)).unwrap_err(),
    ] {
        assert_eq!(err, WriteError::Scan { scan: 0, cause });
    }
}
