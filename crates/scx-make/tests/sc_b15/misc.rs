// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/record_tests.rs` (3ca17ff6e4) `loft_sections`:
//! which section segments each loft wall runs over, read from [`LoftFaces::sources`].

use scx_brep::FaceId;
use scx_brep::op::PlainCx;
use scx_make::Made;
use scx_make::loft::{Loft, LoftEnd, LoftFaces, LoftRules, Section, loft, loft_to_point};
use scx_planar::Segment;

use super::{circle, doc, p3, polygon, solid, xy};

fn rect(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

/// The loop `segs` drawn the other way and started at its `k`th segment (SolidCraft's
/// `rotated(&l.reversed(), k)`).
fn reversed_from(segs: &[Segment], k: usize) -> Vec<Segment> {
    let mut out: Vec<Segment> = segs.iter().rev().map(Segment::reversed).collect();
    out.rotate_left(k);
    out
}

/// The direction from the axis to the middle of segment `s` of a square about it: which side
/// of the square it is, as a unit step along x or y.
fn side(s: &Segment) -> [i8; 2] {
    let m = s.point_at(0.5);
    if m.x.abs() > m.y.abs() {
        [m.x.signum() as i8, 0]
    } else {
        [0, m.y.signum() as i8]
    }
}

fn lofted(sections: &[Section]) -> Made<LoftFaces> {
    let m = loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    m
}

/// `record_tests::loft_sections`: two squares either way round, one drawn backwards from
/// another corner: each wall runs over one side of each, the same side (their middles the
/// same way from the axis); three squares likewise through the middle one; a square to a
/// circle: four walls, each over one side of the square and the circle; to a point: each
/// triangle over one side of the base, every side once.
#[test]
fn loft_walls_name_the_section_segments_they_run_over() {
    let low = rect(10.0);
    let high = reversed_from(&rect(5.0), 2);
    let mid = rect(7.0);
    for order in [[&low, &high], [&high, &low]] {
        let sections = [
            Section::new(xy(0.0), order[0].clone()),
            Section::new(xy(10.0), order[1].clone()),
        ];
        let m = lofted(&sections);
        assert_eq!(m.faces.walls.len(), 4);
        assert_eq!(m.faces.sources.len(), 2);
        for j in 0..4 {
            let [a, b] = [0, 1].map(|k| {
                let s = &m.faces.sources[k][j];
                assert_eq!(s.len(), 1, "wall {j} on section {k}: {s:?}");
                side(&order[k][s[0]])
            });
            assert_eq!(a, b, "wall {j}");
        }
    }
    let three = [
        Section::new(xy(0.0), low.clone()),
        Section::new(xy(5.0), mid.clone()),
        Section::new(xy(10.0), high.clone()),
    ];
    let m = lofted(&three);
    assert_eq!(m.faces.walls.len(), 4);
    let loops = [&low, &mid, &high];
    for j in 0..4 {
        let sides: Vec<[i8; 2]> = (0..3)
            .map(|k| {
                let s = &m.faces.sources[k][j];
                assert_eq!(s.len(), 1, "wall {j} on section {k}: {s:?}");
                side(&loops[k][s[0]])
            })
            .collect();
        assert!(sides.iter().all(|s| *s == sides[0]), "wall {j}: {sides:?}");
    }
    let m = lofted(&[
        Section::new(xy(0.0), low.clone()),
        Section::new(xy(10.0), circle([0.0, 0.0], 6.0)),
    ]);
    assert_eq!(m.faces.walls.len(), 4);
    let mut over: Vec<usize> = (0..4)
        .map(|j| {
            assert_eq!(m.faces.sources[1][j], [0], "wall {j} on the circle");
            let s = &m.faces.sources[0][j];
            assert_eq!(s.len(), 1, "wall {j} on the square: {s:?}");
            s[0]
        })
        .collect();
    over.sort_unstable();
    assert_eq!(over, [0, 1, 2, 3]);
    let base = reversed_from(&rect(10.0), 1);
    let m = loft_to_point(
        &[Section::new(xy(0.0), base)],
        p3(0.0, 0.0, 15.0),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    solid(&m.body);
    assert!(m.faces.start.is_some() && m.faces.end.is_none());
    assert_eq!(m.faces.walls.len(), 4);
    let mut over: Vec<usize> = m.faces.sources[0]
        .iter()
        .map(|s| {
            assert_eq!(s.len(), 1, "{s:?}");
            s[0]
        })
        .collect();
    over.sort_unstable();
    assert_eq!(over, [0, 1, 2, 3]);
}

fn sheet_area(b: &scx_brep::Brep) -> f64 {
    scx_mass::area(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}

fn sheet(sections: &[(f64, Vec<Segment>)], degree: usize) -> Made<scx_make::loft::LoftSheet> {
    let sides: Vec<Vec<scx_make::PatchSide>> = sections
        .iter()
        .map(|(z, s)| super::loft_regions::sides(&xy(*z), s))
        .collect();
    let m = scx_make::loft::loft_sheet(
        &sides,
        degree,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(super::clean(&m.body), scx_check::Class::Sheet);
    m
}

/// Open sections through `scx_make::loft::loft_open`, which matches and turns them as
/// SolidCraft's `loft_sheet` did.
fn open_sheet(sections: &[(f64, Vec<Segment>)]) -> Made<scx_make::loft::LoftSheet> {
    let s: Vec<Section> = sections
        .iter()
        .map(|(z, segs)| Section::new(xy(*z), segs.clone()))
        .collect();
    let m = scx_make::loft::loft_open(&s, &[], &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(super::clean(&m.body), scx_check::Class::Sheet);
    m
}

/// `surfaces.rs::loft_sheet_areas`: a 10 strip lofted 5 up is 50, the top line drawn the other
/// way (turned, not twisted) or in two pieces (the line cut to match) too; through three
/// sections 5 apart, 100; the walls between two 10 squares 4 apart, four faces of 160; through
/// three circles of radius 2 over 10, the cylinder's `2 pi 2 10`. (SolidCraft made the pieces'
/// strip one face; scx keeps a face per matched pair, so that count is not asked.)
#[test]
fn loft_sheet_areas() {
    let seg = |a: f64, b: f64| Segment::line(super::p2(a, 0.0), super::p2(b, 0.0));
    for top in [
        vec![seg(0.0, 10.0)],
        vec![seg(10.0, 0.0)],
        vec![seg(0.0, 5.0), seg(5.0, 10.0)],
    ] {
        let strip = open_sheet(&[(0.0, vec![seg(0.0, 10.0)]), (5.0, top.clone())]);
        super::close(sheet_area(&strip.body), 50.0, 1e-9, &format!("{top:?}"));
    }
    let three: Vec<(f64, Vec<Segment>)> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&z| (z, vec![seg(0.0, 10.0)]))
        .collect();
    super::close(sheet_area(&open_sheet(&three).body), 100.0, 1e-9, "three");
    let walls = sheet(&[(0.0, rect(5.0)), (4.0, rect(5.0))], 1);
    assert_eq!(walls.body.faces().count(), 4);
    super::close(sheet_area(&walls.body), 160.0, 1e-9, "walls");
    let tube: Vec<(f64, Vec<Segment>)> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&z| (z, circle([0.0, 0.0], 2.0)))
        .collect();
    super::close(
        sheet_area(&sheet(&tube, 2).body),
        2.0 * core::f64::consts::PI * 2.0 * 10.0,
        1e-9,
        "tube",
    );
}

/// `surfaces.rs::loft_sheet_refuses_bad_input`, the case `loft_sheet.rs::bad_sections_are_refused`
/// does not hold: a section with a point not finite. scx's curves refuse it when made, so no
/// such section reaches the loft.
#[test]
fn loft_sheet_refuses_a_section_not_finite() {
    let nan = scx_curve::Line::new(p3(f64::NAN, 0.0, 1.0), scx_num::vector3d::Vec3::X);
    assert!(
        matches!(nan, Err(scx_curve::CurveError::NotFinite(_))),
        "{nan:?}"
    );
}

/// The front normals at `p` of every face of `b` whose surface passes through it: two pieces
/// of one wall must agree.
fn normal_through(b: &scx_brep::Brep, p: scx_num::vector3d::Point3) -> scx_num::vector3d::Vec3 {
    let found: Vec<scx_num::vector3d::Vec3> = b
        .faces()
        .filter_map(|f| {
            scx_bodyq::face_normal_at(
                b,
                f.id(),
                p,
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            )
            .unwrap()
        })
        .collect();
    let first = *found
        .first()
        .unwrap_or_else(|| panic!("no face through {p:?}"));
    assert!(
        found.iter().all(|n| (*n - first).length() < 1e-9),
        "faces through {p:?} disagree: {found:?}"
    );
    first
}

/// `surfaces.rs::a_revolved_profile_trims_and_splits_with_its_walls_facing_out` (#13640,
/// #19447): the square x 2..3, y 0..1 turned a quarter about y, its faces facing out of it;
/// trimmed by the plane through the axis half way round it keeps four faces, split by it
/// eight, and every wall left still faces out of the square, both pieces of a split wall alike.
#[test]
fn a_revolved_profile_trims_and_splits_with_its_walls_facing_out() {
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_8};
    use scx_num::vector3d::Vec3;
    let sq = super::region(
        polygon(&[[2.0, 0.0], [3.0, 0.0], [3.0, 1.0], [2.0, 1.0]]),
        vec![],
    );
    let ring = scx_make::revolve_sheet(
        &sq,
        &xy(0.0),
        scx_make::Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    // the turn runs from +x towards +z or -z about +y
    let s = if super::bounds(&ring).1.z > 1.0 {
        1.0
    } else {
        -1.0
    };
    let radial = |a: f64| {
        let (sn, c) = scx_num::fmath::sin_cos(a);
        Vec3::new(c, 0.0, s * sn)
    };
    let o = scx_num::vector3d::Point3::ORIGIN;
    let walls = |a: f64| {
        [
            (o + radial(a) * 2.0 + Vec3::Y * 0.5, radial(a) * -1.0),
            (o + radial(a) * 3.0 + Vec3::Y * 0.5, radial(a)),
            (o + radial(a) * 2.5, -Vec3::Y),
            (o + radial(a) * 2.5 + Vec3::Y, Vec3::Y),
        ]
    };
    let faces_out = |b: &scx_brep::Brep, a: f64| {
        for (p, out) in walls(a) {
            let n = normal_through(b, p);
            assert!((n - out).length() < 1e-6, "at {p:?}: {n:?} vs {out:?}");
        }
    };
    faces_out(&ring, FRAC_PI_8);
    let halfway = scx_surface::Surface::Plane(scx_surface::Plane::new(
        scx_num::frame::Frame::new(o, radial(FRAC_PI_2 / 2.0).cross(Vec3::Y), Vec3::Y).unwrap(),
    ));
    let tool = scx_boolean::Tool::Surface(&halfway);
    let kept = scx_boolean::trim_by(
        &ring,
        tool,
        &[walls(FRAC_PI_8)[1].0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(kept.faces().count(), 4);
    faces_out(&kept, FRAC_PI_8);
    let all: Vec<FaceId> = ring.faces().map(scx_brep::Face::id).collect();
    let split = scx_boolean::split_faces(
        &ring,
        &all,
        &[scx_boolean::Tool::Surface(&halfway)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(split.faces().count(), 8);
    faces_out(&split, FRAC_PI_8);
    faces_out(&split, 3.0 * FRAC_PI_8);
}

/// `surface_kind.rs::a_plane_face_square_to_the_axis_gives_its_lines`: a tube about the x axis
/// (bore 40, wall 8) with a 60 degree V, a land 2 and its end at x = -1, its land the plane
/// x = -1 from radius 40 to 42. Cut by the plane z = 0 through the axis, the land gives its two
/// lines at x = -1, y from -42 to -40 and from 40 to 42. Cut by its own plane it has no lines:
/// SolidCraft answers no section, scx the face itself, a sheet ([`scx_boolean::face_section`]).
#[test]
fn a_plane_face_square_to_the_axis_gives_its_lines() {
    use scx_num::vector3d::Vec3;
    let o = 6.0 * scx_num::fmath::tan(30.0_f64.to_radians());
    // (along the axis, radius), drawn in the frame whose y (the revolve's axis) is world x
    let pts = [
        (-30.0, 40.0),
        (-1.0, 40.0),
        (-1.0, 42.0),
        (-1.0 - o, 48.0),
        (-30.0, 48.0),
    ];
    let outline: Vec<[f64; 2]> = pts.iter().rev().map(|&(x, r)| [r, x]).collect();
    let frame = scx_num::frame::Frame::new(p3(0.0, 0.0, 0.0), -Vec3::Z, Vec3::Y).unwrap();
    let tube = scx_make::revolve(
        &super::region(polygon(&outline), vec![]),
        &frame,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    solid(&tube);
    let land: Vec<FaceId> = tube
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => {
                p.frame().z().as_vec().cross(Vec3::X).length() < 1e-12
                    && (p.frame().origin().x + 1.0).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(land.len(), 1, "{land:?}");
    let by = scx_surface::Surface::Plane(scx_surface::Plane::new(xy(0.0)));
    let cut = scx_boolean::face_section(&tube, land[0], &by, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let mut ys: Vec<[f64; 2]> = cut
        .edges()
        .map(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            assert!(
                (a.x + 1.0).abs() < 1e-9 && (b.x + 1.0).abs() < 1e-9 && a.z.abs() < 1e-9,
                "{a:?} {b:?}"
            );
            [a.y.min(b.y), a.y.max(b.y)]
        })
        .collect();
    ys.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert_eq!(ys.len(), 2, "{ys:?}");
    for (got, want) in ys.iter().zip([[-42.0, -40.0], [40.0, 42.0]]) {
        assert!(
            (got[0] - want[0]).abs() < 1e-9 && (got[1] - want[1]).abs() < 1e-9,
            "{got:?} {want:?}"
        );
    }
    let own = tube.face(land[0]).unwrap().surface().clone();
    let itself = scx_boolean::face_section(&tube, land[0], &own, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert_eq!(itself.faces().count(), 1);
    assert!(
        itself.edges().all(|e| e.fins().count() == 1),
        "a line beside the land itself"
    );
}
