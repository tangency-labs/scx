// Written for solidcorex. Apache-2.0.
//! Scans stay in local millimetres. Only the product tree places them.

use scx_p21::protocol::{
    Ap242Edition::{First, Fourth, Second, Third},
    Protocol, of_exchange,
};
use scx_step::tessellated::{Counted, MeshKind, TessellatedError};
use scx_step::write::{
    Element, FileNames, Need, Scan, ScanCause, ScanChannel, plan, plan_files, write_files,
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

fn refused_channel(scan: Scan, cause: ScanCause) {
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
            refused_channel(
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
    refused_channel(
        scan,
        ScanCause::ChannelValue {
            channel: ScanChannel::Normals,
            point: 2,
        },
    );
    let mut scan = measured(0);
    scan.intensities.as_mut().unwrap()[1] = f64::NAN;
    refused_channel(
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

#[test]
fn edition_one_reports_the_whole_measured_scan_or_refuses_it() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.])]);
    let opts = WriteOptions::default()
        .with_scans([measured(1)], 12)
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
