// Written for solidcorex. Apache-2.0.
//! Point clouds and scans (tangency-labs/scx#427): their points with normals, colours and
//! intensities, where the product tree puts them, and those that are refused.

use scx_num::vector3d::Vec3;
use scx_step::tessellated::{
    Counted, MAX_CLOUD_POINTS, Malformed, MeshKind, TessellatedError, TessellatedMesh,
    TessellatedPoints, tessellated,
};
use scx_step::{Import, ImportWarning, ReadOptions};

use crate::fixture::*;
use crate::placed::{pair, styled};

/// Four points, three of them on the axes.
const POINTS: &str = "((1.,0.,0.),(0.,2.,0.),(0.,0.,3.),(-1.,-2.,-3.))";

/// The representation #90 of `items` as a scan's, in the length unit `unit`, and `data`.
fn scan(unit: &str, items: &str, data: &str) -> String {
    format!(
        "{}#90=SCAN_DATA_SHAPE_REPRESENTATION('',({items}),#2);{data}",
        context(unit)
    )
}

/// The only cloud of `m`, which has nothing else.
fn cloud(m: &TessellatedMesh) -> &TessellatedPoints {
    assert!(m.triangles.is_empty() && m.curves.is_empty());
    let [cloud] = &m.points[..] else {
        panic!("{:?}", m.points);
    };
    cloud
}

fn at(m: &TessellatedMesh, cloud: &TessellatedPoints) -> Vec<[f64; 3]> {
    let at = |i: &u32| m.positions[*i as usize].to_array();
    cloud.points.iter().map(at).collect()
}

/// Why item #10 of `data` is not read.
fn fault(data: &str) -> TessellatedError {
    only(&scan(MM, "#10", data)).mesh.unwrap_err()
}

fn malformed(entity: u64, what: Malformed) -> TessellatedError {
    TessellatedError::Malformed { entity, what }
}

/// The groups of unused content `got` names.
fn unused(got: &Import) -> Vec<(String, usize)> {
    let group = |w: &'_ ImportWarning| match w {
        ImportWarning::Unused { what, count, .. } => Some((what.clone(), *count)),
        _ => None,
    };
    got.read.report.warnings.iter().filter_map(group).collect()
}

#[test]
fn a_point_cloud_is_its_points_in_millimetres() {
    let data = format!("#10=POINT_CLOUD_DATASET('scan 1',{POINTS});");
    for (unit, mm) in [(MM, 1.0), (INCH, 25.4)] {
        let got = only(&scan(unit, "#10", &data));
        assert_eq!(
            (got.name.as_str(), &got.kind, got.representation),
            ("scan 1", &MeshKind::PointCloud, 90)
        );
        let m = got.mesh.unwrap();
        let cloud = cloud(&m);
        assert_eq!((cloud.entity, cloud.within, cloud.link), (10, 10, None));
        assert_eq!(
            at(&m, cloud),
            [[1., 0., 0.], [0., 2., 0.], [0., 0., 3.], [-1., -2., -3.]].map(|p| p.map(|c| c * mm))
        );
        assert!(cloud.normals.is_empty() && cloud.colours.is_empty());
        assert!(cloud.intensities.is_empty());
    }
}

/// The normals are made unit ones, also those whose squares are out of the range of numbers. One
/// of no direction is zero, as a scanner writes it that knows none.
#[test]
fn a_point_cloud_keeps_the_normal_of_each_point() {
    let data = format!(
        "#10=POINT_CLOUD_DATASET_WITH_NORMALS('',{POINTS},\
         ((0.,0.,2.),(3.,0.,-4.),(0.,0.,0.),(0.,1.E-200,0.)));"
    );
    let m = only(&scan(INCH, "#10", &data)).mesh.unwrap();
    let cloud = cloud(&m);
    assert_eq!(cloud.points.len(), 4);
    let [a, b, c, d] = cloud.normals[..] else {
        panic!("{:?}", cloud.normals);
    };
    assert_eq!((a, c, d), (Vec3::Z, Vec3::ZERO, Vec3::Y));
    assert!((b - Vec3::new(0.6, 0.0, -0.8)).length() < 1e-15, "{b:?}");
}

#[test]
fn a_point_cloud_keeps_the_colour_of_each_point() {
    let data = format!(
        "#10=POINT_CLOUD_DATASET_WITH_COLOURS('',{POINTS},\
         ((255,0,0),(0,128,0),(0,0,1),(255,255,255)));"
    );
    let m = only(&scan(MM, "#10", &data)).mesh.unwrap();
    let cloud = cloud(&m);
    assert_eq!(cloud.points.len(), 4);
    assert_eq!(
        cloud.colours,
        [[255, 0, 0], [0, 128, 0], [0, 0, 1], [255, 255, 255]]
    );
    assert!(cloud.normals.is_empty());
}

/// The schema lets one cloud be of several of the kinds.
#[test]
fn a_point_cloud_of_several_kinds_keeps_what_each_gives() {
    let data = format!(
        "#10=(GEOMETRIC_REPRESENTATION_ITEM()POINT_CLOUD_DATASET({POINTS})\
         POINT_CLOUD_DATASET_WITH_COLOURS(((1,2,3),(4,5,6),(7,8,9),(10,11,12)))\
         POINT_CLOUD_DATASET_WITH_INTENSITIES((0.5,1.,2.,-3.))\
         POINT_CLOUD_DATASET_WITH_NORMALS(((1.,0.,0.),(0.,1.,0.),(0.,0.,1.),(-1.,0.,0.)))\
         REPRESENTATION_ITEM('all')SCANNED_DATA_ITEM());"
    );
    let got = only(&scan(MM, "#10", &data));
    assert_eq!(
        (got.name.as_str(), &got.kind),
        ("all", &MeshKind::PointCloud)
    );
    let m = got.mesh.unwrap();
    let cloud = cloud(&m);
    assert_eq!(at(&m, cloud)[1], [0., 2., 0.]);
    assert_eq!(cloud.normals, [Vec3::X, Vec3::Y, Vec3::Z, -Vec3::X]);
    assert_eq!(
        cloud.colours,
        [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]
    );
    assert_eq!(cloud.intensities, [0.5, 1.0, 2.0, -3.0]);
}

/// A scan has its clouds, one of them in lists of two points, the last of one. A cloud it has is
/// not listed again beside it. The scanner belongs to the scan as a whole.
#[test]
fn a_scan_is_its_clouds() {
    let data = "#10=SCAN_3D_MODEL('hall',(#20),(#11,#12));\
        #11=POINT_CLOUD_SUPERDATASET('',2,(#13,#14));#12=POINT_CLOUD_DATASET('',((5.,5.,5.)));\
        #13=POINT_CLOUD_DATASET('',((1.,0.,0.),(2.,0.,0.)));\
        #14=POINT_CLOUD_DATASET_WITH_COLOURS('',((3.,0.,0.)),((9,8,7)));\
        #20=SCANNER_BASIC_PROPERTIES('','device 7',#21,$);\
        #21=AXIS2_PLACEMENT_3D('',#22,$,$);#22=CARTESIAN_POINT('',(0.,0.,0.));";
    let got = read(&scan(MM, "#10,#12", data));
    // Nobody makes a body of a scan, so the list of what bodies are made of has none.
    let doc = scx_brep::Document::default();
    let ex = exchange(&scan(MM, "#10,#12", data));
    assert_eq!(tessellated(&ex, &ReadOptions::default(), &doc).len(), 0);
    let [mesh] = &got.meshes[..] else {
        panic!("{:?}", got.meshes);
    };
    assert_eq!((mesh.name.as_str(), &mesh.kind), ("hall", &MeshKind::Scan));
    let m = mesh.mesh.as_ref().unwrap();
    let clouds: Vec<_> = m
        .points
        .iter()
        .map(|c| (c.entity, c.within, at(m, c)))
        .collect();
    assert_eq!(
        clouds,
        [
            (13, 11, vec![[1., 0., 0.], [2., 0., 0.]]),
            (14, 11, vec![[3., 0., 0.]]),
            (12, 10, vec![[5., 5., 5.]]),
        ]
    );
    assert_eq!(m.points[1].colours, [[9, 8, 7]]);
    let [scanner] = &*mesh.scanners else {
        panic!("expected the scanner of the hall")
    };
    assert_eq!(scanner.entity, 20);
    assert_eq!(scanner.identification, "device 7");
    assert_eq!(scanner.location, scx_num::frame::Frame::WORLD);
    assert_eq!(scanner.uncertainty, None);
    assert!(unused(&got).is_empty());
}

/// The two scans have the same coordinates. Scanner ids run opposite to scan ids.
fn acquisitions() -> String {
    pair(MM, "SCAN_DATA_SHAPE_REPRESENTATION('',(#10,#30,#92),#2)")
        .replace("(100.,0.,0.)", "(30.,0.,0.)")
        + "#10=SCAN_3D_MODEL('A',(#40),(#11));\
           #11=POINT_CLOUD_DATASET_WITH_INTENSITIES('',((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)),(1.,2.,3.));\
           #30=SCAN_3D_MODEL('B',(#20),(#31));\
           #31=POINT_CLOUD_DATASET_WITH_INTENSITIES('',((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)),(4.,5.,6.));\
           #20=SCANNER_BASIC_PROPERTIES('right','device B',#21,$);\
           #21=AXIS2_PLACEMENT_3D('',#22,#23,#24);#22=CARTESIAN_POINT('',(-1.,0.,2.));\
           #23=DIRECTION('',(1.,0.,0.));#24=DIRECTION('',(0.,1.,0.));\
           #40=SCANNER_BASIC_PROPERTIES('left','device A',#41,0.25);\
           #41=AXIS2_PLACEMENT_3D('',#42,$,$);#42=CARTESIAN_POINT('',(5.,6.,7.));"
}

#[test]
fn scanner_frames_stay_local_in_both_placements_and_either_record_order() {
    let data = acquisitions();
    let reversed = data.rsplit_terminator(';').collect::<Vec<_>>().join(";") + ";";
    for file in [data, reversed] {
        let got = read(&file);
        assert!(unused(&got).is_empty());
        assert!(got.built.is_empty());
        let [a, b] = got.meshes.as_slice() else {
            panic!("expected two scans")
        };
        assert_eq!((a.entity, b.entity), (10, 30));
        for (scan, id, name, device, origin, x, z, uncertainty, values) in [
            (
                a,
                40,
                "left",
                "device A",
                [5., 6., 7.],
                Vec3::X,
                Vec3::Z,
                Some(0.25),
                [1., 2., 3.],
            ),
            (
                b,
                20,
                "right",
                "device B",
                [-1., 0., 2.],
                Vec3::Y,
                Vec3::X,
                None,
                [4., 5., 6.],
            ),
        ] {
            let [scanner] = &*scan.scanners else {
                panic!("expected one device on {}", scan.name)
            };
            assert_eq!(scanner.entity, id);
            assert_eq!(scanner.name, name);
            assert_eq!(scanner.identification, device);
            assert_eq!(scanner.location.origin().to_array(), origin);
            assert_eq!(*scanner.location.x(), x);
            assert_eq!(*scanner.location.z(), z);
            assert_eq!(scanner.uncertainty, uncertainty);
            let mesh = scan.mesh.as_ref().unwrap();
            assert_eq!(
                at(mesh, cloud(mesh)),
                [[0., 0., 0.], [3., 0., 0.], [0., 4., 0.]]
            );
            assert_eq!(cloud(mesh).intensities, values);
            let places: Vec<_> = got
                .read
                .products
                .placements_of_mesh(scan.entity)
                .map(|p| {
                    p.world
                        .placed()
                        .unwrap()
                        .apply(mesh.positions[1])
                        .to_array()
                })
                .collect();
            assert_eq!(places, [[3., 0., 0.], [30., 3., 0.]]);
        }
    }
}

fn unread_scanner(got: &Import, entity: u64) {
    assert_eq!(unused(got), [("point clouds and scans".to_owned(), 1)]);
    assert!(got.read.report.warnings.contains(&ImportWarning::Unused {
        what: "point clouds and scans".to_owned(),
        count: 1,
        first: entity,
    }));
}

#[test]
fn dropping_one_scanner_reference_keeps_the_other_scan_and_all_the_points() {
    let data = acquisitions();
    let both = read(&data);
    let detached = data.replace("'A',(#40)", "'A',()");
    let one = read(&detached);
    unread_scanner(&one, 40);
    let absent = read(&detached.replace(
        "#40=SCANNER_BASIC_PROPERTIES('left','device A',#41,0.25);",
        "",
    ));
    assert!(unused(&absent).is_empty());
    for got in [one, absent] {
        assert!(got.meshes[0].scanners.is_empty());
        assert_eq!(got.meshes[0].mesh, both.meshes[0].mesh);
        assert_eq!(got.meshes[1], both.meshes[1]);
    }
}

#[test]
fn a_scanner_claimed_by_two_scans_stays_unread_under_its_own_id() {
    let data = acquisitions().replace("'B',(#20)", "'B',(#40,#20)");
    let got = read(&data);
    unread_scanner(&got, 40);
    assert!(got.meshes[0].scanners.is_empty());
    let [scanner] = &*got.meshes[1].scanners else {
        panic!("expected B alone")
    };
    assert_eq!(scanner.entity, 20);
    assert!(got.meshes.iter().all(|m| m.mesh.is_ok()));
    let kept = scx_step::nets::read(
        &exchange(&data),
        &ReadOptions::default(),
        &Default::default(),
    )
    .unwrap();
    assert_eq!(kept.iter().map(|net| net.root()).collect::<Vec<_>>(), [40]);
}

#[test]
fn scanner_lengths_use_the_scan_unit_and_a_repeated_reference_counts_once() {
    let data = "#10=SCAN_3D_MODEL('',(#30,#20,#20),(#11));\
        #11=POINT_CLOUD_DATASET('',((0.,0.,0.)));\
        #30=SCANNER_BASIC_PROPERTIES('','second',#21,$);\
        #20=(REPRESENTATION_ITEM('probe')SCANNER_BASIC_PROPERTIES('dev',#21,0.5)SCANNER_PROPERTY());\
        #21=AXIS2_PLACEMENT_3D('',#22,$,$);#22=CARTESIAN_POINT('',(1.,0.,0.));";
    let got = read(&scan(INCH, "#10,#11", data));
    assert!(unused(&got).is_empty());
    let [scanner, second] = &*got.meshes[0].scanners else {
        panic!("expected two distinct scanner records")
    };
    assert_eq!((scanner.entity, second.entity), (20, 30));
    assert_eq!(scanner.name, "probe");
    assert_eq!(scanner.location.origin().to_array(), [25.4, 0., 0.]);
    assert_eq!(scanner.uncertainty, Some(12.7));
    assert_eq!(got.read.meshes[0].scanners, got.meshes[0].scanners);
}

#[test]
fn a_bad_scanner_property_does_not_cost_the_scan_its_points() {
    for record in [
        "SCANNER_PROPERTY('other')",
        "(REPRESENTATION_ITEM('')SCANNER_BASIC_PROPERTIES('dev',#21,$)SCANNER_PROPERTY()UNKNOWN_PROPERTY())",
        "SCANNER_BASIC_PROPERTIES('','bad frame',#11,$)",
        "SCANNER_BASIC_PROPERTIES('','bad axis',#23,$)",
        "SCANNER_BASIC_PROPERTIES('','bad uncertainty',#21,0.)",
        "SCANNER_BASIC_PROPERTIES('','angle',#21,PLANE_ANGLE_MEASURE(1.))",
    ] {
        let data = format!(
            "#10=SCAN_3D_MODEL('',(#20),(#11));\
            #11=POINT_CLOUD_DATASET('',{POINTS});#20={record};\
            #21=AXIS2_PLACEMENT_3D('',#22,$,$);#22=CARTESIAN_POINT('',(0.,0.,0.));\
            #23=AXIS2_PLACEMENT_3D('',#22,#24,#24);#24=DIRECTION('',(0.,0.,1.));"
        );
        let got = read(&scan(MM, "#10", &data));
        unread_scanner(&got, 20);
        assert!(got.meshes[0].scanners.is_empty());
        assert_eq!(got.meshes[0].mesh.as_ref().unwrap().positions.len(), 4);
    }
}

/// A scanner whose place has three coordinates in each part, or an axis left out, and whose
/// uncertainty is a number of a length, is read. With one coordinate too few, or another type in
/// the length, the record is left to the report, and the scan's points are the same.
#[test]
fn a_scanner_is_placed_in_space_and_its_uncertainty_is_a_length() {
    let read_with = |point: &str, z: &str, x: &str, uncertainty: &str| {
        let direction = |id: u32, ratios: &str| match ratios {
            "$" => ("$".to_owned(), String::new()),
            _ => (format!("#{id}"), format!("#{id}=DIRECTION('',({ratios}));")),
        };
        let ((z, z_record), (x, x_record)) = (direction(24, z), direction(25, x));
        read(&scan(
            MM,
            "#10",
            &format!(
                "#10=SCAN_3D_MODEL('',(#20),(#11));#11=POINT_CLOUD_DATASET('',{POINTS});\
                #20=SCANNER_BASIC_PROPERTIES('','dev',#21,{uncertainty});\
                #21=AXIS2_PLACEMENT_3D('',#22,{z},{x});#22=CARTESIAN_POINT('',({point}));\
                {z_record}{x_record}"
            ),
        ))
    };
    let (origin, up, along) = ("0.,0.,0.", "0.,0.,1.", "1.,0.,0.");
    let points = |got: &Import| got.meshes[0].mesh.as_ref().unwrap().positions.clone();
    let want = points(&read_with(origin, "$", "$", "$"));
    assert_eq!(want.len(), 4);
    for (point, z, x, uncertainty, mm) in [
        (origin, "$", "$", "$", None),
        (origin, up, "$", "2", Some(2.0)),
        (origin, "$", along, "LENGTH_MEASURE(1.)", Some(1.0)),
        (origin, up, along, "POSITIVE_LENGTH_MEASURE(1.)", Some(1.0)),
        (origin, "0.,1.,0.", along, "$", None),
    ] {
        let got = read_with(point, z, x, uncertainty);
        let [scanner] = &got.meshes[0].scanners[..] else {
            panic!("{z} {x} {uncertainty}: {:?}", got.meshes[0].scanners);
        };
        assert_eq!(scanner.uncertainty, mm);
        let ups = if z == "0.,1.,0." { Vec3::Y } else { Vec3::Z };
        assert_eq!(
            (*scanner.location.z(), *scanner.location.x()),
            (ups, Vec3::X)
        );
        assert_eq!(unused(&got), []);
        assert_eq!(points(&got), want);
    }
    for (point, z, x, uncertainty) in [
        (origin, "1.,0.", "0.,1.", "$"),
        (origin, "0.,1.", "$", "$"),
        (origin, up, "1.,0.", "$"),
        ("0.,0.", up, along, "$"),
        ("0.", "$", "$", "$"),
        ("0.,0.,PLANE_ANGLE_MEASURE(0.)", up, along, "$"),
        (origin, up, "1.,0.,PLANE_ANGLE_MEASURE(0.)", "$"),
        (origin, up, along, "LENGTH_MEASURE(PLANE_ANGLE_MEASURE(1.))"),
        (origin, up, along, "LENGTH_MEASURE(LENGTH_MEASURE(1.))"),
        (origin, up, along, "LENGTH_MEASURE('1')"),
    ] {
        let got = read_with(point, z, x, uncertainty);
        unread_scanner(&got, 20);
        assert!(got.meshes[0].scanners.is_empty(), "{point} {z} {x}");
        assert_eq!(points(&got), want);
    }
}

/// The clouds of a superdataset are a list, which may have one twice; those of a scan are a set.
#[test]
fn a_cloud_listed_twice_in_a_superdataset_is_there_twice() {
    let clouds =
        "#11=POINT_CLOUD_DATASET('',((1.,2.,3.)));#12=POINT_CLOUD_DATASET('',((4.,5.,6.)));";
    for (item, want) in [
        (
            "POINT_CLOUD_SUPERDATASET('',1,(#11,#12,#11))",
            vec![11, 12, 11],
        ),
        ("SCAN_3D_MODEL('',(),(#11,#12,#11))", vec![11, 12]),
    ] {
        let m = only(&scan(MM, "#10", &format!("#10={item};{clouds}")))
            .mesh
            .unwrap();
        let got: Vec<_> = m.points.iter().map(|c| c.entity).collect();
        assert_eq!(
            (got, m.positions.len()),
            (want.clone(), want.len()),
            "{item}"
        );
    }
}

/// The part is used at the origin, and turned a quarter about Z and moved to (100, 0, 0): its
/// cloud is at both, in millimetres, with the colour and layer a point set would have.
#[test]
fn the_product_tree_places_a_point_cloud_with_its_part() {
    for (unit, mm) in [(MM, 1.0), (INCH, 25.4)] {
        let data = pair(unit, "SCAN_DATA_SHAPE_REPRESENTATION('',(#10,#92),#2)")
            + "#10=POINT_CLOUD_DATASET_WITH_NORMALS('skin',((1.,2.,3.)),((1.,0.,0.)));"
            + &styled(800, 10, "red", "1.,0.,0.")
            + "#850=PRESENTATION_LAYER_ASSIGNMENT('scans','',(#10));";
        let got = read(&data);
        let [cloud] = &got.meshes[..] else {
            panic!("{:?}", got.meshes);
        };
        assert_eq!(cloud.style.as_ref().unwrap().colour, [1., 0., 0.]);
        assert_eq!(
            cloud.layers.iter().map(|l| &**l).collect::<Vec<_>>(),
            ["scans"]
        );
        let m = cloud.mesh.as_ref().unwrap();
        let tree = &got.read.products;
        let placed: Vec<_> = tree
            .placements_of_mesh(10)
            .map(|p| {
                let part = &tree.parts[tree.instances[p.instance].part];
                assert_eq!((part.name.as_str(), p.representation), ("Block", 90));
                let world = p.world.placed().unwrap();
                let n = world.apply_vec(m.points[0].normals[0]);
                (world.apply(m.positions[0]).to_array(), n)
            })
            .collect();
        let want = [
            ([mm, 2. * mm, 3. * mm], Vec3::X),
            ([100. - 2. * mm, mm, 3. * mm], Vec3::Y),
        ];
        assert_eq!(placed.len(), 2);
        for ((p, n), (q, along)) in placed.into_iter().zip(want) {
            assert!((0..3).all(|k| (p[k] - q[k]).abs() < 1e-12), "{p:?} {q:?}");
            assert!((n - along).length() < 1e-15, "{n:?}");
        }
        assert_eq!(unused(&got), []);
        let only = ImportWarning::OnlyMeshes { meshes: 1 };
        assert!(got.read.report.warnings.contains(&only));
    }
}

#[test]
fn a_point_cloud_whose_lists_do_not_fit_is_refused_and_says_why() {
    let two = "((0.,0.,0.),(1.,0.,0.))";
    let normals = |n: &str| format!("POINT_CLOUD_DATASET_WITH_NORMALS('',{two},{n})");
    let colours = |c: &str| format!("POINT_CLOUD_DATASET_WITH_COLOURS('',{two},{c})");
    let intensities = |i: &str| format!("POINT_CLOUD_DATASET_WITH_INTENSITIES('',{two},{i})");
    for (what, item) in [
        (Malformed::List, "POINT_CLOUD_DATASET('')".into()),
        (Malformed::List, "POINT_CLOUD_DATASET('',7)".into()),
        (Malformed::Run, "POINT_CLOUD_DATASET('',())".into()),
        (
            Malformed::Coordinate,
            "POINT_CLOUD_DATASET('',((0.,0.)))".into(),
        ),
        (
            Malformed::Coordinate,
            "POINT_CLOUD_DATASET('',((0.,0.,$)))".into(),
        ),
        (
            Malformed::Coordinate,
            "POINT_CLOUD_DATASET('',((0.,0.,1.E99)))".into(),
        ),
        (
            Malformed::Coordinate,
            "POINT_CLOUD_DATASET('',(0.,0.,0.))".into(),
        ),
        (Malformed::List, normals("$")),
        (Malformed::PointDataCount, normals("()")),
        (Malformed::PointDataCount, normals("((0.,0.,1.))")),
        (
            Malformed::PointDataCount,
            normals("((0.,0.,1.),(0.,0.,1.),(0.,0.,1.))"),
        ),
        (Malformed::PointData, normals("((0.,0.,1.),(0.,1.))")),
        (Malformed::PointData, normals("((0.,0.,1.),(0.,1.,.T.))")),
        (Malformed::PointDataCount, colours("((1,2,3))")),
        (Malformed::PointData, colours("((1,2,3),(1,2,256))")),
        (Malformed::PointData, colours("((1,2,3),(1,2,-1))")),
        (Malformed::PointData, colours("((1,2,3),(1,2,0.5))")),
        (Malformed::PointDataCount, intensities("(1.)")),
        (Malformed::PointData, intensities("(1.,'x')")),
    ] {
        assert_eq!(
            fault(&format!("#10={item};")),
            malformed(10, what),
            "{item}"
        );
    }
    let clouds = format!("#11=POINT_CLOUD_DATASET('',{two});#12=POINT_CLOUD_DATASET('',{two});");
    for (what, item) in [
        // The first has to have as many as said, the last no more.
        (Malformed::PointCount, "3,(#11,#12)"),
        (Malformed::PointCount, "1,(#11,#12)"),
        (Malformed::Count, "0,(#11,#12)"),
        (Malformed::Count, "-2,(#11,#12)"),
        (Malformed::Count, "9000000000000000000,(#11,#12)"),
        (Malformed::List, "2,$"),
        (Malformed::Item, "2,(#11,#99)"),
        (Malformed::Item, "2,(#11,7)"),
    ] {
        let data = format!("#10=POINT_CLOUD_SUPERDATASET('',{item});{clouds}");
        assert_eq!(fault(&data), malformed(10, what), "{item}");
    }
    // One that holds itself, or a set of triangles, and a cloud in a tessellated set.
    for (item, entity) in [
        ("POINT_CLOUD_SUPERDATASET('',2,(#11,#10))", 10),
        ("SCAN_3D_MODEL('',(),(#11,#13))", 13),
        ("TESSELLATED_GEOMETRIC_SET('',(#11))", 11),
    ] {
        let triangles = "#13=TRIANGULATED_POINT_CLOUD_DATASET('',#11,((1,2,1)));";
        let got = fault(&format!("#10={item};{clouds}{triangles}"));
        assert!(
            matches!(got, TessellatedError::Unsupported { entity: e, .. } if e == entity),
            "{got:?}"
        );
    }
}

/// A number with no end is no parameter of a file, so it is none of a point.
#[test]
fn a_number_past_the_range_is_refused() {
    for (cloud, what) in [
        (
            "POINT_CLOUD_DATASET('',((0.,0.,1.E999)))",
            Malformed::Coordinate,
        ),
        (
            "POINT_CLOUD_DATASET_WITH_NORMALS('',((0.,0.,1.)),((0.,0.,1.E999)))",
            Malformed::PointData,
        ),
        (
            "POINT_CLOUD_DATASET_WITH_INTENSITIES('',((0.,0.,1.)),(-1.E999))",
            Malformed::PointData,
        ),
    ] {
        assert_eq!(fault(&format!("#10={cloud};")), malformed(10, what));
    }
}

/// The clouds of a file have one budget, asked before a point is read, and none of it is taken of
/// the meshes: a cloud past it is refused, whole, and what stands beside is read.
#[test]
fn more_points_than_the_budget_are_refused_and_take_no_mesh_its_own() {
    let half = MAX_CLOUD_POINTS / 2 + 1;
    let points = vec!["(0.,0.,0.)"; half].join(",");
    let data = format!(
        "#10=POINT_CLOUD_DATASET('',({points}));#11=SCAN_3D_MODEL('',(),(#10,#12));\
         #12=POINT_CLOUD_DATASET('',((1.,1.,1.)));#13=TRIANGULATED_SURFACE_SET('',#30,3,(),(),((1,2,3)));\
         #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));"
    );
    // Listed apart, each is an item of its own.
    let apart = format!("#89=SCAN_DATA_SHAPE_REPRESENTATION('',(#10),#2);{data}");
    let got = read(&scan(MM, "#11,#13", &apart)).meshes;
    let reads: Vec<_> = got.iter().map(|m| (m.entity, m.mesh.is_ok())).collect();
    assert_eq!(reads, [(10, true), (11, false), (13, true)]);
    assert_eq!(
        got[1].mesh,
        Err(TessellatedError::TooMany {
            entity: 11,
            what: Counted::Points,
            count: half + 1,
            left: MAX_CLOUD_POINTS - half,
        })
    );
}

/// The same cloud named by a hundred thousand scans is read as often as the budget has points for,
/// and no more.
#[test]
fn a_cloud_named_by_many_scans_is_charged_each_time() {
    const EACH: usize = 1_000;
    let points = vec!["(0.,0.,0.)"; EACH].join(",");
    let mut data = format!("#10=POINT_CLOUD_DATASET('',({points}));");
    let scans = 100..100 + (MAX_CLOUD_POINTS / EACH + 500) as u64;
    for id in scans.clone() {
        data += &format!("#{id}=SCAN_3D_MODEL('',(),(#10));");
    }
    let items: Vec<_> = scans.map(|id| format!("#{id}")).collect();
    let got = read(&scan(MM, &items.join(","), &data)).meshes;
    let read = got.iter().filter(|m| m.mesh.is_ok()).count();
    assert_eq!((got.len(), read), (items.len(), MAX_CLOUD_POINTS / EACH));
}

/// A cloud in units that do not read says so, or is read in those assumed.
#[test]
fn a_point_cloud_in_no_units_is_read_in_those_assumed() {
    let data = "#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));\
                #90=SCAN_DATA_SHAPE_REPRESENTATION('',(#10),#2);\
                #10=POINT_CLOUD_DATASET('',((1.,2.,3.)));";
    let got = only(data).mesh;
    assert!(
        matches!(
            got,
            Err(TessellatedError::Units {
                representation: 90,
                ..
            })
        ),
        "{got:?}"
    );
    let mut opts = ReadOptions::default();
    opts.assume_units = Some(scx_p21::units::Units {
        len: 10.0,
        ..Default::default()
    });
    let got = read_with(data, &opts, &scx_num::budget::Stop::new()).meshes;
    let m = got[0].mesh.as_ref().unwrap();
    assert_eq!(at(m, cloud(m)), [[10., 20., 30.]]);
}

/// A cloud no representation lists is left out and said to be; one that is listed is not.
#[test]
fn a_point_cloud_in_no_representation_is_named_as_left_out() {
    let data = "#10=POINT_CLOUD_DATASET('',((1.,2.,3.)));#11=POINT_CLOUD_DATASET('',((1.,2.,3.)));";
    assert_eq!(
        unused(&read(&scan(MM, "#10", data))),
        [("point clouds and scans".to_owned(), 1)]
    );
    assert_eq!(unused(&read(&scan(MM, "#10,#11", data))), []);
}
