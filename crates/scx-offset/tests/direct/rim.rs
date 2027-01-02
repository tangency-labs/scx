// Written for solidcorex. Apache-2.0.
//! Plane offsets through circular and straight chamfers.
use super::*;
use scx_num::error::ErrorKind;

fn stock(cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    stock_of(17., cx)
}

fn stock_of(tall: f64, cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let stock = scx_make::cylinder(&frame(0., 0., 0.), mm(10.), mm(tall), cx)
        .unwrap()
        .body;
    let edges = stock
        .edges()
        .filter(|e| e.start().id() == e.end().id())
        .map(scx_brep::Edge::id)
        .collect();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let ids = [0., tall].map(|z| {
        b.faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-8),
            )
            .unwrap()
            .id()
    });
    (b, ids)
}

fn volume(h: f64, lands: [f64; 2]) -> f64 {
    let loss = lands
        .into_iter()
        .map(|w| 10. * w * w - w * w * w / 3.)
        .sum::<f64>();
    core::f64::consts::PI * (100. * h - loss)
}

// At distance d between the axes the final contact of a 45-degree
// land of width w is at depth w + d, not w. Until then, integrate
// the overlap of the cylindrical and conical disks in each section.
#[test]
fn two_partial_lands_end_at_their_last_generators() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let caps = ends.map(|id| off.changes.faces.kept(id)[0]);
    let b = off.body;
    for (depth, expected) in [
        (0.499, 5027.176563390297),
        (0.5, 5026.548245743669),
        (0.501, 5025.919927212951),
    ] {
        let mut ids = caps;
        for _ in 0..2 {
            ids.reverse();
            let result = direct::move_faces(&b, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
            let gone = depth >= 0.5;
            assert_eq!(result.body.faces().len(), if gone { 3 } else { 5 });
            assert!((valid(&result.body, cx) - expected).abs() < 1e-7);
            no_tool(&result.changes);
            for f in b.faces() {
                let lost = gone && matches!(f.surface(), Surface::Cone(_));
                assert_eq!(result.changes.faces.kept(f.id()).is_empty(), lost);
            }
            assert_eq!(result.report.warnings.len(), if gone { 2 } else { 0 });
            for w in &result.report.warnings {
                let WarningKind::FaceUsedUp {
                    after: Some(after), ..
                } = w.kind
                else {
                    panic!("{w:?}");
                };
                assert!((after.mm() - 0.5).abs() < 1e-8);
            }
        }
    }
}

#[test]
fn moving_one_end_off_a_partial_land_keeps_the_opposite_trim() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let [lo, hi] = ends.map(|id| off.changes.faces.kept(id)[0]);
    let b = off.body;
    let before = valid(&b, cx);
    for (cap, other, dz) in [(lo, hi, 0.5), (hi, lo, -0.7)] {
        let mut full = PlainCx::new();
        let motion = Motion::Translate(Vec3::Z * dz);
        let cut = direct::move_faces(&b, &[cap], motion, &mut full.cx(&doc)).unwrap();
        assert_eq!(cut.report.work, full.charged());
        no_tool(&cut.changes);
        for id in [cap, wall(&b), other] {
            assert_eq!(cut.changes.faces.kept(id), [id]);
        }
        for edge in b.edges().filter(|e| {
            e.ends().iter().all(|&v| {
                let z = b.vertex(v).unwrap().point().z;
                if cap == lo { z > 16. } else { z < 1. }
            })
        }) {
            assert_eq!(
                edge.geometry(),
                cut.body.edge(edge.id()).unwrap().geometry()
            );
        }
        let area = 100. * core::f64::consts::PI;
        let want = (before + area * 17.) / 2. - dz.abs() * area;
        assert_eq!(cut.body.faces().len(), 4);
        assert!((valid(&cut.body, cx) - want).abs() < 1e-7);
        // The pair search takes a share of what is left, so a smaller grant can also do with less work. It is the
        // same body then, or `Exhausted`.
        let work = cut.report.work;
        for grant in [
            0,
            1,
            work / 8,
            work / 2,
            work - 1,
            work,
            2 * work,
            16 * work,
        ] {
            let mut short = PlainCx::with_budget(grant);
            match direct::move_faces(&b, &[cap], motion, &mut short.cx(&doc)) {
                Ok(done) => {
                    assert!(grant > work / 2, "{grant}");
                    assert!(done.report.work <= work.min(grant), "{grant}");
                    assert!(scx_brep::op::deferred(&done.body).is_empty());
                    assert_eq!(done.report.warnings, cut.report.warnings);
                    assert_eq!(done.body.faces().len(), 4);
                    assert!((valid(&done.body, cx) - want).abs() < 1e-7);
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
                    assert!(grant < 16 * work);
                }
            }
        }
        let again = direct::move_faces(&cut.body, &[other], Motion::Offset(mm(-0.6)), cx).unwrap();
        assert_eq!(again.body.faces().len(), 3);
        assert!((valid(&again.body, cx) - area * (16.4 - dz.abs())).abs() < 1e-7);
    }
}

/// The bevel goes with its last piece only where that is thinner than the resolution, measured
/// along its slope at the widest. The wall's axis stands 0.3 off, so the end takes the last of the
/// bevel along when it is 0.5 in; `left` of it remains at `0.5 - left / sqrt 2`. A piece as wide as
/// the resolution may be refused, but never dropped.
#[test]
fn the_last_of_a_partial_bevel_goes_only_below_the_resolution() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let area = 100. * core::f64::consts::PI;
    // The other end's bevel takes away the same as this one did.
    let half = (valid(&off.body, cx) + area * 17.) / 2.;
    for cap in ends.map(|id| off.changes.faces.kept(id)[0]) {
        for (left, faces) in [
            (2e-5, Some(5)),
            (1e-5, None),
            (9e-6, Some(4)),
            (1e-9, Some(4)),
        ] {
            let depth = 0.5 - left / 2_f64.sqrt();
            let got = direct::move_faces(&off.body, &[cap], Motion::Offset(mm(-depth)), cx);
            let Some(faces) = faces else {
                assert!(got.is_err() || got.is_ok_and(|d| d.body.faces().len() == 5));
                continue;
            };
            let got = got.unwrap();
            assert_eq!(got.body.faces().len(), faces, "{left:e}");
            assert!((valid(&got.body, cx) - (half - depth * area)).abs() < 1e-7);
        }
    }
}

/// An end pushed in and far along itself in one move comes to the plane it was asked to, and the
/// bevel it passes is gone, as without the way along.
#[test]
fn an_end_pushed_along_itself_too_passes_the_last_of_the_bevel() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock(cx);
    let by = Motion::Translate(Vec3::new(0.18, 0.24, 1_099_511_627_776.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let area = 100. * core::f64::consts::PI;
    let half = (valid(&off.body, cx) + area * 17.) / 2.;
    let cap = off.changes.faces.kept(ends[0])[0];
    for along in [0., 1_048_576., -1_099_511_627_776.] {
        let by = Motion::Translate(Vec3::new(along, 0., 0.7));
        let got = direct::move_faces(&off.body, &[cap], by, cx).unwrap();
        assert_eq!(got.body.faces().len(), 4, "{along}");
        let low = got.body.vertices().map(|v| v.point().z);
        let low = low.fold(f64::INFINITY, f64::min);
        assert!((low - 0.7).abs() < 1e-9, "{along}: {low}");
        assert!((valid(&got.body, cx) - (half - 0.7 * area)).abs() < 1e-7);
    }
}

// Each horizontal slice is the overlap of disks of radii 10 and
// min(9.8 + z, 9.8 + 17 - z), centres separated by the lateral travel.
// The reference volumes integrate that lens area over the cap interval.
#[test]
fn an_eccentric_wall_leaves_only_part_of_each_bevel() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, [bottom, top]) = stock(cx);
    let side = wall(&b);
    let by = Vec3::new(0.18, 0.24, -0.05);
    for picks in [[side, bottom], [bottom, side]] {
        let prepared = direct::prepare(&b, &picks, cx).unwrap();
        let mut full = PlainCx::new();
        let moved = prepared
            .apply(Motion::Translate(by), &mut full.cx(&doc))
            .unwrap();
        assert_eq!(moved.report.work, full.charged());
        no_tool(&moved.changes);
        assert_eq!(moved.body.faces().len(), 5);
        let [c, lo, hi] = [side, bottom, top].map(|id| {
            let kept = moved.changes.faces.kept(id);
            assert_eq!(kept.len(), 1);
            kept[0]
        });
        for f in [lo, hi] {
            let cap = moved.body.face(f).unwrap();
            assert!(cap.uses().any(|u| u.edge().fins().any(|fin| fin.face == c)));
            assert!(cap.uses().any(|u| u.edge().fins().any(|fin| {
                matches!(
                    moved.body.face(fin.face).unwrap().surface(),
                    Surface::Cone(_)
                )
            })));
        }
        assert!((valid(&moved.body, cx) - 5350.444029475856).abs() < 1e-7);
        let back = direct::move_faces(&moved.body, &[lo, c], Motion::Translate(-by), cx).unwrap();
        assert_eq!(back.body.edges().len(), b.edges().len());
        assert!((valid(&back.body, cx) - volume(17., [0.2; 2])).abs() < 1e-7);
    }
}

#[test]
fn both_bevels_touch_at_a_single_generator_before_the_wall_cuts_the_caps() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, _) = stock(cx);
    let side = wall(&b);
    let motion = Motion::Translate(Vec3::new(0.12, 0.16, 0.));
    let out = direct::move_faces(&b, &[side], motion, cx).unwrap();
    no_tool(&out.changes);
    assert!((valid(&out.body, cx) - 5336.954386496133).abs() < 1e-7);
    assert_eq!(out.body.faces().len(), 5);
    let mut short = PlainCx::with_budget(out.report.work - 1);
    assert!(direct::move_faces(&b, &[side], motion, &mut short.cx(&doc)).is_err());
}

/// The wall stops a hair short of a bevel's narrow end, exactly on the seams of both: it still
/// leaves the end whole, and the part goes back to where it was. The volumes integrate the
/// overlap of the two discs of each level.
#[test]
fn a_wall_a_hair_short_of_a_bevels_end_on_both_seams_is_trimmed() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let steep = [[0., 0.], [10., 0.], [10., 14.], [9.8, 17.], [0., 17.]];
    let thin = [
        [0., 0.],
        [0.4, 0.],
        [0.5, 0.1],
        [0.5, 39.8],
        [0.4, 40.],
        [0., 40.],
    ];
    for (profile, by, want) in [
        (&steep[..], 0.199_999, 5_312.559_170_796_6),
        (&thin[..], 0.099_991, 31.348_445_616_6),
    ] {
        let b = turned(profile, cx);
        let by = Vec3::X * -by;
        let out = direct::move_faces(&b, &[wall(&b)], Motion::Translate(by), cx).unwrap();
        no_tool(&out.changes);
        assert!((valid(&out.body, cx) - want).abs() < 1e-7);
        let home = Motion::Translate(-by);
        let back = direct::move_faces(&out.body, &[wall(&out.body)], home, cx).unwrap();
        assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-7);
    }
}

/// The wall's seam and the bevels' at angles of their own. Moved along x the wall opens both bevels
/// about angle 0, so a seam there crosses the rims that are cut. The part does not depend on any
/// of them, and comes home with its faces and with no ring cut but at a seam. The volume
/// integrates the overlap of the two discs of each level.
#[test]
fn the_wall_and_the_bevels_may_each_have_a_seam_of_their_own() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let turned = |z: f64, up: Vec3, degrees: f64| {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        Frame::new(Point3::new(0., 0., z), up, Vec3::new(c, s, 0.)).unwrap()
    };
    // The wall's in the opening, a bevel's in it, one shared by the bevels alone, and none.
    for [side, low, high] in [
        [0., 40., -70.],
        [90., 0., 180.],
        [90., 0., 0.],
        [120., 200., -100.],
    ] {
        let name = format!("{side} {low} {high}");
        let bar = scx_make::cylinder(&turned(0., Vec3::Z, side), mm(10.), mm(17.), cx).unwrap();
        let mut b = bar.body;
        for (z, up, seam) in [(0., Vec3::Z, low), (17., -Vec3::Z, high)] {
            let f = turned(z, up, seam);
            let tool = scx_make::cone(&f, [mm(9.8), mm(43.8)], mm(34.), cx).unwrap();
            b = scx_boolean::boolean(&b, &tool.body, scx_boolean::BooleanOp::Intersect, cx)
                .unwrap()
                .body;
        }
        let whole = volume(17., [0.2; 2]);
        assert!((valid(&b, cx) - whole).abs() < 1e-7, "{name}");
        let by = Vec3::X * -0.3;
        let out = direct::move_faces(&b, &[wall(&b)], Motion::Translate(by), cx).unwrap();
        no_tool(&out.changes);
        assert_eq!(out.body.faces().len(), 5, "{name}");
        let got = valid(&out.body, cx);
        assert!((got - 5_335.470_878_188_2).abs() < 1e-7, "{name}: {got}");
        let home = Motion::Translate(-by);
        let back = direct::move_faces(&out.body, &[wall(&out.body)], home, cx).unwrap();
        assert!((valid(&back.body, cx) - whole).abs() < 1e-7, "{name}");
        assert_eq!(back.body.faces().len(), 5, "{name}");
        // Three seams and four rings, and a ring in two where its wall and bevel have seams that
        // differ. Bevels with one seam between them share it with the wall.
        let seam = |f: scx_brep::Face<'_>| match f.surface() {
            Surface::Cylinder(c) => Some(c.frame().x().as_vec()),
            Surface::Cone(c) => Some(c.frame().x().as_vec()),
            _ => None,
        };
        let round: Vec<Vec3> = back.body.faces().filter_map(seam).collect();
        let of_wall = seam(back.body.face(wall(&back.body)).unwrap()).unwrap();
        let split = round.iter().filter(|x| (**x - of_wall).length() > 1e-6);
        let split = split.count();
        assert_eq!(back.body.edges().len(), 7 + split, "{name}");
        assert!(split == 0 || (low - high).abs() > 1e-9, "{name}");
    }
}

/// The wall stops 9e-6 short of a bevel's end. What decides is the bevel left there, measured
/// along its slope: thinner than the resolution, it is cut open there, as at the contact itself.
/// Else its two rings stay whole and the part has the edges it was given.
#[test]
fn a_bevel_is_cut_open_where_less_than_the_resolution_is_left() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // The bevels at the bottom and at the top, `[in, up]`; the way; the volume; the edges.
    let equal = [[0.2, 0.2], [0.2, 0.2]];
    let (s, c) = scx_num::fmath::sin_cos(0.7);
    for ([lo, hi], way, by, want, edges) in [
        // 1.27e-5 left, then 2.0e-5, then nothing.
        (equal, -Vec3::X, 0.199_991, 5_336.954_499_585_3, 7),
        (
            [[0.3, 0.6], [1., 0.4]],
            Vec3::new(c, s, 0.),
            0.299_991,
            5_319.569_175_749_5,
            7,
        ),
        (equal, -Vec3::X, 0.2, 5_336.954_386_496_1, 5),
    ] {
        let profile = [
            [0., 0.],
            [10. - lo[0], 0.],
            [10., lo[1]],
            [10., 17. - hi[1]],
            [10. - hi[0], 17.],
            [0., 17.],
        ];
        let b = turned(&profile, cx);
        let out = direct::move_faces(&b, &[wall(&b)], Motion::Translate(way * by), cx).unwrap();
        assert!((valid(&out.body, cx) - want).abs() < 1e-7, "{by}");
        assert_eq!(out.body.edges().len(), edges, "{by}");
    }
    // 9.04e-6 left of a bevel ten times as wide as it is high.
    let b = turned(&[[0., 0.], [8., 0.], [10., 0.2], [10., 17.], [0., 17.]], cx);
    let by = Motion::Translate(Vec3::X * -1.999_991);
    let out = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    assert!((valid(&out.body, cx) - 5_322.711_530_307_4).abs() < 1e-7);
    assert_eq!(out.body.edges().len(), 4);
    // Just the resolution left, 6e-6 in and 8e-6 up: that strip is still there, 1e-5 wide.
    let b = turned(
        &[[0., 0.], [9.7, 0.], [10., 0.4], [10., 17.], [0., 17.]],
        cx,
    );
    let by = Motion::Translate(Vec3::X * -0.299_994);
    let out = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    assert!((valid(&out.body, cx) - 5_335.090_524_863_7).abs() < 1e-7);
    assert_eq!(out.body.edges().len(), 5);
    let ends: Vec<Point3> = out.body.vertices().map(scx_brep::Vertex::point).collect();
    let on = |p: Point3| ends.iter().any(|q| q.distance(p) < 1e-10);
    assert!(on(Point3::new(9.7, 0., 0.)), "{ends:?}");
    assert!(on(Point3::new(9.700_006, 0., 8e-6)), "{ends:?}");
}

/// A foot flaring out under a neck and a spire on a ledge have one face on each support too, a
/// wall, two caps and a cone, but an edge that turns inwards: they are not what the supports
/// bound together. The neck moved past the foot's rim is refused by name, and the wall under the
/// spire, whose foot then hangs over, takes no material with it.
#[test]
fn a_part_with_an_edge_that_turns_inwards_is_not_trimmed() {
    use scx_local::{LocalError, LocalRefusal, ReplaceRefusal};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let neck = core::f64::consts::PI * 25.;
    let foot = turned(&[[0., 0.], [6.8, 0.], [5., 1.8], [5., 2.], [0., 2.]], cx);
    assert!((valid(&foot, cx) - (frustum(6.8, 5., 1.8) + neck * 0.2)).abs() < 1e-9);
    let by = Motion::Translate(Vec3::X * 0.3);
    let out = direct::move_faces(&foot, &[wall(&foot)], by, cx);
    let Err(scx_offset::OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
        ReplaceRefusal::LoopCrossesItself { .. },
    )))) = out
    else {
        panic!("{:?}", out.map(|d| valid(&d.body, cx)));
    };
    let spire = turned(&[[0., 0.], [5., 0.], [5., 5.], [3., 5.], [0., 6.5]], cx);
    let by = Motion::Translate(Vec3::X * 2.05);
    let out = direct::move_faces(&spire, &[wall(&spire)], by, cx).unwrap();
    let truth = neck * 5. + frustum(3., 0., 1.5);
    assert!((valid(&out.body, cx) - truth).abs() < 1e-9);
}

#[test]
fn a_cap_can_land_on_or_pass_the_parallel_and_move_again() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for depth in [0.19_f64, 0.2, 0.21, 0.5] {
        let moved = direct::move_faces(&b, &[ids[0]], Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(moved.body.faces().len(), if w > 0. { 5 } else { 4 });
        assert!((valid(&moved.body, cx) - volume(17. - depth, [w, 0.2])).abs() < 1e-7);
        assert_eq!(moved.changes.faces.kept(ids[0]), [ids[0]]);
        assert_eq!(
            moved.body.face(ids[1]).unwrap().surface(),
            b.face(ids[1]).unwrap().surface()
        );
        no_tool(&moved.changes);
        // the land is used up after its own 0.2, on the rim the cap has now (row PF7500)
        if w > 0. {
            assert_eq!(moved.report.warnings, []);
        } else {
            let [w] = &moved.report.warnings[..] else {
                panic!("{depth}: {:?}", moved.report.warnings)
            };
            let WarningKind::FaceUsedUp {
                at,
                after: Some(after),
                clear: None,
                others: 0,
            } = w.kind
            else {
                panic!("{depth}: {w:?}")
            };
            let [x, y, z] = at.map(Mm::mm);
            assert!((after.mm() - 0.2).abs() < 1e-8 && (z - depth).abs() < 1e-8);
            assert!((x * x + y * y - 100.).abs() < 1e-8, "{depth}: {at:?}");
        }
        let next = direct::move_faces(
            &moved.body,
            &[ids[0]],
            Motion::Translate(Vec3::Z * 0.25),
            cx,
        )
        .unwrap();
        assert!((valid(&next.body, cx) - volume(16.75 - depth, [0., 0.2])).abs() < 1e-7);
    }
}

#[test]
fn two_caps_lose_only_the_lands_they_pass_in_either_order() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for top in [0.15_f64, 0.2, 0.5] {
        let mut with = [
            (ids[0], Vec3::new(0.25, 0., 0.5)),
            (ids[1], Vec3::new(0., 0.75, -top)),
        ]
        .map(|(id, v)| {
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0,
            )
        });
        for _ in 0..2 {
            with.reverse();
            let made = direct::replace_faces(&b, &with, cx).unwrap();
            let w = (0.2 - top).max(0.);
            assert!((valid(&made.body, cx) - volume(16.5 - top, [0., w])).abs() < 1e-7);
            assert_eq!(made.body.faces().len(), if w > 0. { 4 } else { 3 });
            for (id, target) in &with {
                assert_eq!(made.changes.faces.kept(*id), [*id]);
                assert_eq!(made.body.face(*id).unwrap().surface(), target);
            }
            for face in b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            {
                let upper = face
                    .uses()
                    .any(|u| u.edge().fins().any(|v| v.face == ids[1]));
                assert_eq!(
                    made.changes.faces.kept(face.id()).is_empty(),
                    !upper || w == 0.
                );
            }
            no_tool(&made.changes);
        }
    }
    assert!(
        direct::move_faces(
            &b,
            &ids,
            Motion::Offset(mm(-0.5)),
            &mut PlainCx::with_budget(1).cx(&doc)
        )
        .is_err()
    );
}

#[test]
fn a_rotated_distant_pair_closes_at_the_same_offset() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    let mut draft = b.edit();
    draft
        .transform(
            &Affine::rotation(Point3::ORIGIN, Vec3::Y, 1.07).unwrap(),
            &doc,
        )
        .unwrap();
    draft
        .transform(
            &Affine::translation(Vec3::new(630000., -220500., 693000.)),
            &doc,
        )
        .unwrap();
    let far = draft.finish(&doc).unwrap().0;
    for depth in [0.1999_f64, 0.2, 0.2001] {
        let made = direct::move_faces(&far, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(made.body.faces().len(), if w > 0. { 5 } else { 3 });
        assert!((valid(&made.body, cx) - volume(17. - 2. * depth, [w; 2])).abs() < 1e-6);
        no_tool(&made.changes);
    }
}

#[test]
fn countersinks_on_one_lid_end_at_their_own_parallels() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut b = scx_make::block(&frame(-10., -10., 0.), [mm(20.), mm(20.), mm(12.)], cx)
        .unwrap()
        .body;
    for (x, width) in [(-4., 0.5), (4., 1.)] {
        let bit = scx_make::cylinder(&frame(x, 0., -1.), mm(2.), mm(14.), cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&b, &bit, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let edge = b
            .edges()
            .find(|e| {
                let p = e.start().point();
                e.start().id() == e.end().id() && (p.z - 12.).abs() < 1e-8 && (p.x - x).abs() < 3.
            })
            .unwrap()
            .id();
        b = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body;
    }
    let lid = b
        .faces()
        .find(|f| {
            matches!(
                f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - 12.).abs() < 1e-8
                        && p.frame().z().as_vec().z.abs() > 0.99
            )
        })
        .unwrap()
        .id();
    for d in [0.5_f64, 0.75, 1., 1.25] {
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(-d)), cx).unwrap();
        let w = (1. - d).max(0.);
        let pi = core::f64::consts::PI;
        let want = (400. - 8. * pi) * (12. - d) - pi * w * w * (2. + w / 3.);
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7);
        assert_eq!(moved.body.faces().len(), if w > 0. { 9 } else { 8 });
        assert_eq!(moved.body.face(lid).unwrap().loops().len(), 3);
        no_tool(&moved.changes);
    }
}

/// The profile `(radius, height)` turned about the z axis.
fn turned(profile: &[[f64; 2]], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    turned_in(&f, profile, cx)
}

/// The profile turned about the y axis of `f`, its radii along x.
fn turned_in(f: &Frame, profile: &[[f64; 2]], cx: &mut Cx<'_>) -> Brep {
    use scx_num::vector2d::Point2;
    let points = profile.iter().map(|&[r, z]| Point2::new(r, z));
    let sides = points
        .clone()
        .zip(points.cycle().skip(1))
        .map(|(p, q)| scx_planar::Segment::line(p, q))
        .collect();
    let region = scx_planar::Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    scx_make::revolve(&region, f, scx_make::Turn::Full, cx)
        .unwrap()
        .body
}

/// A frustum's volume.
fn frustum(a: f64, b: f64, h: f64) -> f64 {
    core::f64::consts::PI * h * (a * a + a * b + b * b) / 3.
}

/// The outer wall tapers from 12 to 10 over the whole height, so the lid never passes it. The
/// countersink at the lid's hole still goes, for a move as for an offset.
#[test]
fn a_taper_the_lid_does_not_pass_is_no_obstacle() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = turned(
        &[[3., 0.], [12., 0.], [10., 17.], [3.5, 17.], [3., 16.5]],
        cx,
    );
    let lid = b
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 17.).abs() < 1e-8),
        )
        .unwrap()
        .id();
    for d in [0.25_f64, 0.5, 0.625, 3.] {
        let h = 17. - d;
        let left = (0.5 - d).max(0.);
        let hole = core::f64::consts::PI * 9. * (h - left) + frustum(3., 3. + left, left);
        let want = frustum(12., 12. - 2. * h / 17., h) - hole;
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(-d)), cx).unwrap();
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7, "{d}");
        assert_eq!(moved.body.faces().len(), if left > 0. { 5 } else { 4 });
        no_tool(&moved.changes);
        // An offset of exactly the band's height is refused.
        if d != 0.5 {
            let ask = [(lid, mm(-d))];
            let by = crate::in_plane::offset_faces(&b, &ask, scx_offset::Join::Extend, cx).unwrap();
            assert!((valid(&by.body, cx) - want).abs() < 1e-7, "{d}");
        }
        // By the plain call the countersink goes down with the lid at its size, 0.5 by 0.5.
        let hole = core::f64::consts::PI * 9. * (h - 0.5) + frustum(3., 3.5, 0.5);
        let want = frustum(12., 12. - 2. * h / 17., h) - hole;
        let ask = [(lid, mm(-d))];
        let by = scx_offset::offset_faces(&b, &ask, scx_offset::Join::Extend, cx).unwrap();
        assert!(
            (valid(&by.body, cx) - want).abs() < 1e-7,
            "{d}, at its size"
        );
        assert_eq!(by.body.faces().len(), 5);
    }
}

/// A picked chamfer goes with the cap, and one whose cylinder is replaced by a wider one is
/// judged against the new cylinder: neither is healed away.
#[test]
fn a_band_moved_with_the_cap_or_its_wall_stays() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, [_, cap]) = stock(cx);
    let beside = |face: FaceId, cone: bool| {
        b.faces()
            .find(|f| {
                (if cone {
                    matches!(f.surface(), Surface::Cone(_))
                } else {
                    matches!(f.surface(), Surface::Cylinder(_))
                }) && f.uses().any(|u| u.edge().fins().any(|v| v.face == face))
            })
            .unwrap()
            .id()
    };
    let land = beside(cap, true);
    let wall = beside(land, false);
    let made = direct::move_faces(&b, &[cap, land], Motion::Translate(-Vec3::Z * 0.5), cx).unwrap();
    assert!((valid(&made.body, cx) - volume(16.5, [0.2, 0.2])).abs() < 1e-7);
    assert_eq!(made.changes.faces.kept(land), [land]);

    // The cone runs on to radius 10.1 at 16.7, below the new cap at 16.75.
    let shift = Affine::translation(-Vec3::Z * 0.25);
    let lid = b
        .face(cap)
        .unwrap()
        .surface()
        .transformed(&shift)
        .unwrap()
        .0;
    let Surface::Cylinder(c) = b.face(wall).unwrap().surface() else {
        unreachable!()
    };
    let wide = scx_surface::Cylinder::new(*c.frame(), mm(10.1), c.sense()).unwrap();
    let with = [(cap, lid), (wall, Surface::Cylinder(wide))];
    let made = direct::replace_faces(&b, &with, cx).unwrap();
    let want = frustum(9.8, 10.1, 0.3)
        + core::f64::consts::PI * 10.1 * 10.1 * (16.7 - 0.3)
        + frustum(10.1, 10.05, 0.05);
    assert!((valid(&made.body, cx) - want).abs() < 1e-7);
    assert_eq!(made.changes.faces.kept(land), [land]);
}

/// A shaft of radius 10 from -10 to 0, and on it a land `r = 10 - 32 z` up to the cap of radius
/// 6 at 1/8. The planes are `z = at - 2^-47 x`, each written through an origin on the axis and
/// through one `2^28` out: the same plane. How far the cap has travelled is read over
/// the circle the land ends on, so it cannot depend on that origin. A plane that stops short
/// of any of the circle by more than rounding leaves the land.
#[test]
fn a_replacement_plane_is_the_same_through_any_of_its_points() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = turned(
        &[[0., -10.], [10., -10.], [10., 0.], [6., 0.125], [0., 0.125]],
        cx,
    );
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.125))
        .unwrap()
        .id();
    let (lean, far) = (scx_num::fmath::powi(2., -47), scx_num::fmath::powi(2., 28));
    let zone = b.resolution().zone().mm();
    // Faces and volume, or a refusal.
    let disc = |at: f64| 100. * core::f64::consts::PI * (10. + at);
    let short = far * lean;
    let cut = 10. - 32. * short;
    let cases = [
        // Short of the circle by 2^-19: 6e-5 of radius, and the land stays.
        (short, Some((4, disc(0.) + frustum(10., cut, short)))),
        // Across the circle by 7e-14 either way: the shaft cut there.
        (0., Some((3, disc(0.)))),
        // Touches the circle at its highest point, and well past it.
        (-10. * lean, Some((3, disc(0.)))),
        (-0.25, Some((3, disc(-0.25)))),
        // The far rim: just clear of it, and nearer than the resolution.
        (-10. + 1.1 * zone, Some((3, disc(-10. + 1.1 * zone)))),
        (-10. + 0.9 * zone, None),
    ];
    for (at, want) in cases {
        for (x, z) in [(0., at), (far, at - short)] {
            let to = Frame::new(Point3::new(x, 0., z), Vec3::new(lean, 0., 1.), Vec3::Y).unwrap();
            let asked = Surface::Plane(scx_surface::Plane::new(to));
            let made = direct::replace_faces(&b, &[(cap, asked.clone())], cx);
            let Some((faces, volume)) = want else {
                assert!(made.is_err(), "{at:e} from {x}");
                continue;
            };
            let made = made.unwrap();
            assert_eq!(made.body.faces().len(), faces, "{at:e} from {x}");
            assert!(
                (valid(&made.body, cx) - volume).abs() < 1e-6,
                "{at:e} from {x}"
            );
            let kept = made.changes.faces.kept(cap);
            assert_eq!(kept.len(), 1, "{at:e} from {x}");
            assert_eq!(made.body.face(kept[0]).unwrap().surface(), &asked);
            no_tool(&made.changes);
        }
    }
}

/// A shaft along `(2, 1, 2) / 3` with a land of slope 32768 up to a cap at the origin, moved by
/// a long oblique translation whose products along the axis cancel. In the first the sum comes
/// out past the land's far circle by `2^-31`, though the cap stops short of it by `3 x 2^-31`,
/// which is 4.6e-5 of radius. The second goes a quarter further. The same plane given as a
/// replacement is answered alike.
#[test]
fn an_oblique_translation_passes_only_what_it_surely_passes() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let h = two(-12) - two(-31);
    let axis = Vec3::new(2., 1., 2.) / 3.;
    let side = Vec3::new(1., 0., -1.);
    let f = Frame::new(Point3::ORIGIN, side.cross(axis), side).unwrap();
    let b = turned_in(
        &f,
        &[
            [0., -h - 10.],
            [10., -h - 10.],
            [10., -h],
            [10. - 32768. * h, 0.],
            [0., 0.],
        ],
        cx,
    );
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin() == Point3::ORIGIN))
        .unwrap();
    let short = Vec3::new(-two(26), 3. * two(-29), two(26) - 3. * two(-13));
    let Surface::Plane(plane) = cap.surface() else {
        unreachable!()
    };
    let n = plane.frame().z().as_vec();
    let n = if n.dot(axis) < 0. { -n } else { n };
    assert_eq!(n.x.to_bits(), n.z.to_bits());
    // The rounded sum is past the circle, the sum itself is not.
    let travel = n.x * (short.x + short.z) + n.y * short.y;
    assert!(short.dot(n) < -h && travel > -h);
    for (extra, gone) in [(0., false), (0.375, true)] {
        let v = short - Vec3::Z * extra;
        let to = cap
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        for made in [
            direct::move_faces(&b, &[cap.id()], Motion::Translate(v), cx),
            direct::replace_faces(&b, &[(cap.id(), to)], cx),
        ] {
            if !gone {
                // As without the rule: what is left of the land is under the resolution.
                assert!(made.is_err(), "{extra}");
                continue;
            }
            let made = made.unwrap();
            assert_eq!(made.body.faces().len(), 3);
            let want = 100. * core::f64::consts::PI * (travel - 0.25 + h + 10.);
            assert!((valid(&made.body, cx) - want).abs() < 1e-5);
            no_tool(&made.changes);
        }
    }
}

/// The same land standing on the z axis and `2^17` beside it. The cap stops `2^-30` short of the
/// land's far circle, which leaves it `2^-15` wide, over three times the resolution: it has not
/// been passed, and stays as a fourth face, wherever the shaft stands.
#[test]
fn a_steep_land_is_passed_or_not_wherever_the_shaft_stands() {
    let two = |n: i32| scx_num::fmath::powi(2., n);
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let h = two(-12) - two(-31);
    for x in [0., two(17)] {
        let f = Frame::new(Point3::new(x, 0., 0.), -Vec3::Y, Vec3::X).unwrap();
        let b = turned_in(
            &f,
            &[
                [0., -h - 10.],
                [10., -h - 10.],
                [10., -h],
                [10. - 32768. * h, 0.],
                [0., 0.],
            ],
            cx,
        );
        let cap = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.))
            .unwrap();
        for (by, gone) in [(-h + two(-30), false), (-h - 0.25, true)] {
            let v = Vec3::Z * by;
            let to = cap
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for made in [
                direct::move_faces(&b, &[cap.id()], Motion::Translate(v), cx),
                direct::move_faces(&b, &[cap.id()], Motion::Offset(mm(by)), cx),
                direct::replace_faces(&b, &[(cap.id(), to)], cx),
            ] {
                let made = made.unwrap();
                let top = by + h;
                // The far circle of the land, and the rim of the cap when it stops above that.
                let (mut rings, want) = if gone {
                    (vec![10.], 100. * core::f64::consts::PI * (10. + top))
                } else {
                    let r = 10. - 32768. * top;
                    (
                        vec![r, 10.],
                        1000. * core::f64::consts::PI + frustum(10., r, top),
                    )
                };
                rings.push(10.);
                assert_eq!(made.body.faces().len(), rings.len() + 1, "{by:e} at {x:e}");
                let mut radii: Vec<f64> = made
                    .body
                    .vertices()
                    .map(|v| scx_num::fmath::hypot(v.point().x - x, v.point().y))
                    .collect();
                radii.sort_by(f64::total_cmp);
                assert_eq!(radii.len(), rings.len(), "{by:e} at {x:e}");
                for (r, ring) in radii.iter().zip(&rings) {
                    assert!((r - ring).abs() < 1e-7, "{radii:?}, {by:e} at {x:e}");
                }
                assert!(
                    (valid(&made.body, cx) - want).abs() < 1e-6,
                    "{by:e} at {x:e}"
                );
                no_tool(&made.changes);
            }
        }
    }
}

// A cap slide changes the ruling intervals but not the traced lower
// boundary. That boundary has no exact pcurve to write from scratch.
#[test]
fn the_other_end_can_slide_above_a_traced_conical_cut() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = |y, z| Frame::new(Point3::new(0., y, z), Vec3::Z, Vec3::Y).unwrap();
    let bar = scx_make::cylinder(&at(0.20001, -8.5), mm(10.), mm(25.5), cx).unwrap();
    let cone = scx_make::cone(&at(0., 0.), [mm(9.8), mm(43.8)], mm(34.), cx).unwrap();
    let b = scx_boolean::boolean(&bar.body, &cone.body, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let lid = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().origin().z>16.))
        .unwrap()
        .id();
    let before = valid(&b, cx);
    for dz in [-0.02, 0.25] {
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(dz)), cx).unwrap();
        assert_eq!(moved.changes.faces.kept(lid), [lid]);
        for edge in b
            .edges()
            .filter(|e| e.start().point().z < 1. && e.end().point().z < 1.)
        {
            assert_eq!(
                edge.geometry(),
                moved.body.edge(edge.id()).unwrap().geometry()
            );
        }
        let expected = before + 100. * core::f64::consts::PI * dz;
        assert!((valid(&moved.body, cx) - expected).abs() < 1e-7);
    }
}

/// Moving the wall alone along its own axis changes nothing, however far: the ends stay where
/// they were, to the last of the part's own digits (t2 1349N: a cap came back 0.00004 short).
#[test]
fn a_wall_moved_along_itself_leaves_the_ends_where_they_stand() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let tall = 17.00004;
    let (b, _) = stock_of(tall, cx);
    let far = 1_099_511_627_776.;
    let ends = |b: &Brep| {
        let mut z: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(|f| f.uses().next().unwrap().start().point().z)
            .collect();
        z.sort_by(f64::total_cmp);
        z
    };
    for along in [0., far, -far] {
        let by = Motion::Translate(Vec3::new(-0.3, 0., along));
        let got = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
        let z = ends(&got.body);
        assert_eq!(z.len(), 2);
        assert!(
            z[0].abs() < 1e-9 && (z[1] - tall).abs() < 1e-9,
            "{along}: {z:?}"
        );
        assert!((valid(&got.body, cx) - 5_335.483_444_558_848).abs() < 1e-6);
    }
}

/// The same bar with its seam stored as a line that starts `3 * far` below it, or above it for
/// a line that runs down.
fn seam_from(b: &Brep, far: f64, way: f64, cx: &Cx<'_>) -> Brep {
    use scx_brep::EdgeShape;
    let id = wall(b);
    let face = b.face(id).unwrap();
    let seam = face
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().all(|f| f.face == id))
        .unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("a straight seam")
    };
    let scx_curve::Curve::Line(line) = curve else {
        panic!("a straight seam")
    };
    let (p, q) = (line.point(interval.min()), line.point(interval.max()));
    let (low, high) = if p.z < q.z { (p, q) } else { (q, p) };
    assert_eq!((low.z, high.z), (0., 15.));
    let start = Point3::new(low.x, low.y, -3. * far * way);
    let line = scx_curve::Line::new(start, Vec3::Z * (3. * way)).unwrap();
    let ends = if way > 0. {
        [far, far + 5.]
    } else {
        [far - 5., far]
    };
    let up = seam.start().point().z < seam.end().point().z;
    let ids = [seam.start().id(), seam.end().id()];
    let ends_of = if up == (way > 0.) {
        ids
    } else {
        [ids[1], ids[0]]
    };
    let flip = up != (way > 0.);
    assert_eq!(face.loops().len(), 1);
    let path: Vec<_> = face
        .uses()
        .map(|u| {
            let turned = flip && u.edge().id() == seam.id();
            let sense = if turned {
                u.sense().reversed()
            } else {
                u.sense()
            };
            (u.edge().id(), sense)
        })
        .collect();
    let mut d = b.edit();
    let e = d.edge_mut(seam.id()).unwrap();
    e.ends = ends_of;
    e.shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Line(line),
        interval: scx_num::extent1d::Extent1d::new(ends[0], ends[1]).unwrap(),
    };
    let fitted = d.exact_loops(face.surface(), &[path], cx.doc).unwrap();
    d.edit_face(id, |r| r.loops = fitted).unwrap();
    d.finish(cx.doc).unwrap().0
}

/// A seam whose line starts far off cannot be stopped on the new end: its parameters are too
/// coarse. Such a bar is built anew, one whose line starts near keeps its far end.
#[test]
fn a_seam_stored_far_off_still_ends_on_the_new_cap() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ends) = stock_of(15., cx);
    let by = Motion::Translate(Vec3::new(-0.25, 0., 0.));
    let off = direct::move_faces(&b, &[wall(&b)], by, cx).unwrap();
    let caps = ends.map(|id| off.changes.faces.kept(id)[0]);
    let before = valid(&off.body, cx);
    let area = 100. * core::f64::consts::PI;
    let want = (before + area * 15.) / 2. - 0.5 * area;
    for far in [0., 16_777_216., 68_719_476_736.] {
        for way in [1., -1.] {
            let b = seam_from(&off.body, far, way, cx);
            for (cap, dz) in [(caps[0], 0.5), (caps[1], -0.5)] {
                let case = format!("{far} {way} {dz}");
                let motion = Motion::Translate(Vec3::Z * dz);
                let cut = direct::move_faces(&b, &[cap], motion, cx).unwrap();
                assert_eq!(cut.body.faces().len(), 4, "{case}");
                assert!((valid(&cut.body, cx) - want).abs() < 1e-7, "{case}");
                assert_eq!(cut.body.face(wall(&b)).is_some(), far == 0., "{case}");
                for e in cut.body.edges() {
                    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                        continue;
                    };
                    let scx_curve::Curve::Line(line) = curve else {
                        continue;
                    };
                    let ends = [interval.min(), interval.max()].into_iter().zip(e.ends());
                    for (t, v) in ends {
                        let at = cut.body.vertex(v).unwrap().point();
                        // One rounding, of the height itself, however far off the line starts.
                        let (o, d) = (line.origin(), line.direction());
                        let short = (scx_num::eft::fma(d.z, t, o.z) - at.z).abs();
                        assert!(short < 1e-9, "{case} {short}");
                    }
                }
            }
        }
    }
}

fn with_notch(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    let ball = scx_make::sphere(&frame(7., 7., 8.), mm(5.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(b, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

// A spherical bite shortens a rail of the first bevel. The other
// bevel, when present, ends on neither of its support planes.
#[test]
fn flat_bevels_run_out_on_their_far_rails() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for dual in [false, true] {
        let block = cube(cx);
        let edges = block
            .edges()
            .filter(|e| {
                let at = |p: Point3| (p.x - 10.).abs() < 1e-8 && (p.z - 10.).abs() < 1e-8;
                let other = |p: Point3| (p.x + 10.).abs() < 1e-8 && (p.y + 10.).abs() < 1e-8;
                let (a, b) = (e.start().point(), e.end().point());
                (at(a) && at(b)) || (dual && other(a) && other(b))
            })
            .map(scx_brep::Edge::id)
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        };
        let b = with_notch(&scx_blend::blend(&block, &[ask], cx).unwrap().done.body, cx);
        let cap = |n: Vec3| {
            b.faces().find(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs()>0.99999 && (p.frame().origin()-Point3::ORIGIN).dot(n)>9.9)).unwrap().id()
        };
        let mut ids = vec![cap(Vec3::X)];
        if dual {
            ids.push(cap(-Vec3::Y));
        }
        let bevels:Vec<_>=b.faces().filter(|f|matches!(f.surface(),Surface::Plane(p) if (0.7..0.71).contains(&p.frame().z().as_vec().x.abs()))).map(scx_brep::Face::id).collect();
        assert_eq!(bevels.len(), ids.len());
        for depth in [0.999, 1., 1.001, 1.4] {
            let shift = if dual { depth } else { 0. };
            let supports: Vec<_> = ids
                .iter()
                .rev()
                .map(|&id| {
                    let delta = if id == cap(Vec3::X) {
                        -Vec3::X
                    } else {
                        Vec3::Y
                    };
                    let plane = b
                        .face(id)
                        .unwrap()
                        .surface()
                        .transformed(&Affine::translation(delta * depth))
                        .unwrap()
                        .0;
                    (id, plane)
                })
                .collect();
            for moved in [
                direct::move_faces(&b, &ids, Motion::Offset(mm(-depth)), cx).unwrap(),
                direct::replace_faces(&b, &supports, cx).unwrap(),
            ] {
                let v = valid(&moved.body, cx);
                let current: Vec<_> = ids
                    .iter()
                    .map(|&id| {
                        let [now] = moved.changes.faces.kept(id)[..] else {
                            panic!("missing cap at {depth}")
                        };
                        let Surface::Plane(plane) = moved.body.face(now).unwrap().surface() else {
                            panic!("cap changed kind")
                        };
                        let normal = if id == cap(Vec3::X) {
                            Vec3::X
                        } else {
                            -Vec3::Y
                        };
                        assert!(plane.frame().z().as_vec().dot(normal).abs() > 1. - 1e-10);
                        assert!(
                            ((plane.frame().origin() - Point3::ORIGIN).dot(normal) - (10. - depth))
                                .abs()
                                < 1e-8
                        );
                        now
                    })
                    .collect();
                for &id in &bevels {
                    assert_eq!(moved.changes.faces.kept(id).is_empty(), depth >= 1.);
                }
                if depth < 1. {
                    assert_eq!(moved.body.faces().len(), b.faces().len());
                    continue;
                }
                // Independent stock, already cut to size before subtracting the ball.
                let reference = with_notch(
                    &scx_make::block(
                        &frame(-10., -10. + shift, -10.),
                        [mm(20. - depth), mm(20. - shift), mm(20.)],
                        cx,
                    )
                    .unwrap()
                    .body,
                    cx,
                );
                assert!((v - valid(&reference, cx)).abs() < 1e-7);
                assert_eq!(moved.body.faces().len(), reference.faces().len());
                for p in reference.vertices() {
                    assert!(
                        moved
                            .body
                            .vertices()
                            .any(|q| q.point().distance(p.point()) <= b.resolution().zone().mm())
                    );
                }
                let next = direct::move_faces(&moved.body, &current, Motion::Offset(mm(-0.1)), cx)
                    .unwrap();
                assert!(valid(&next.body, cx) < v);
            }
        }
    }
}

fn block_at([x, y, z]: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(x, y, z), size.map(mm), cx)
        .unwrap()
        .body
}

/// A block of 20 mm with a bevel of `leg` along its +X, +Z edge, less `cut`.
fn bevelled(leg: f64, cut: &Brep, cx: &mut Cx<'_>) -> Brep {
    let block = cube(cx);
    let edges = block
        .edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x > 9.9 && v.point().z > 9.9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(leg))),
        section: Section::Chord,
    };
    let b = scx_blend::blend(&block, &[ask], cx).unwrap().done.body;
    scx_boolean::boolean(&b, cut, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn cap_and_land(b: &Brep) -> [FaceId; 2] {
    let flat = |good: &dyn Fn(Vec3) -> bool| {
        b.faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| good(n)))
            .unwrap()
            .id()
    };
    [flat(&|n| n.x > 0.99), flat(&|n| (0.7..0.71).contains(&n.x))]
}

/// `b` with its +X face in by `depth`, both ways of asking: the volume, and the bevel said once.
fn used_up(b: &Brep, depth: f64, volume: f64, cx: &mut Cx<'_>) {
    let [cap, land] = cap_and_land(b);
    let plane = b.face(cap).unwrap().surface();
    let asked = Affine::translation(Vec3::X * -depth);
    let asked = plane.transformed(&asked).unwrap().0;
    for moved in [
        direct::move_faces(b, &[cap], Motion::Offset(mm(-depth)), cx),
        direct::replace_faces(b, &[(cap, asked)], cx),
    ] {
        let moved = moved.unwrap();
        let got = valid(&moved.body, cx);
        assert!((got - volume).abs() < 1e-7, "{depth}: {got}, not {volume}");
        assert!(moved.changes.faces.kept(land).is_empty());
        let said = |w: &&Warning| {
            matches!(w.kind, WarningKind::FaceUsedUp { .. }) && w.entity == Entity::Face(land)
        };
        assert_eq!(moved.report.warnings.iter().filter(said).count(), 1);
    }
}

/// A bore through the far rail: the wall comes to the bevel on both sides of it. The bevel is not
/// taken away first there, and the move is built with it in place.
#[test]
fn a_bore_through_the_far_rail_is_passed() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bore = scx_make::cylinder(&frame(9., 1., -15.), mm(0.25), mm(40.), cx)
        .unwrap()
        .body;
    let b = bevelled(1., &bore, cx);
    let [cap, land] = cap_and_land(&b);
    for depth in [1., 1.001, 1.4] {
        let moved = direct::move_faces(&b, &[cap], Motion::Offset(mm(-depth)), cx).unwrap();
        // What is left of the bore's disc: the part `h` and more behind its middle.
        let h: f64 = (depth - 1.) / 0.25;
        let left = if h < 1. {
            0.0625 * (scx_num::fmath::acos(h) - h * (1. - h * h).sqrt())
        } else {
            0.
        };
        let volume = 20. * (20. * (20. - depth) - left);
        assert!((valid(&moved.body, cx) - volume).abs() < 1e-7, "{depth}");
        assert!(moved.changes.faces.kept(land).is_empty());
    }
}

/// A pocket at the end of the cap reaches into the bevel. Its roof meets the bevel along a line
/// that runs with the rails and is no far rail.
#[test]
fn a_pocket_under_the_end_of_a_bevel_goes_on_under_the_wall() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let pocket = block_at([8.5, 5., 7.], [5., 10., 2.5], cx);
    let b = bevelled(1., &pocket, cx);
    for depth in [1., 1.001, 1.4] {
        let taken = (1.5 - depth) * 5. * 2.5;
        used_up(&b, depth, 400. * (20. - depth) - taken, cx);
    }
}

/// A slot across the wall cuts the far rail in two, and its floor ends the bevel between them.
#[test]
fn a_slot_that_cuts_the_far_rail_leaves_one_bevel() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let slot = block_at([-20., -2., 9.5], [40., 5., 5.], cx);
    let b = bevelled(1., &slot, cx);
    for depth in [1., 1.001, 1.4] {
        used_up(&b, depth, (400. - 5. * 0.5) * (20. - depth), cx);
    }
}

/// A deep slot parts the bevel. The cap goes in until 1e-5 mm of both halves is left, just the zone,
/// and then on: the halves go together, however the part stands and whichever way each rounds.
#[test]
fn both_halves_of_a_bevel_as_wide_as_the_zone_go_together() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let slot = block_at([-20., -2., 8.], [40., 5., 5.], cx);
    let b = bevelled(1., &slot, cx);
    for turn in [0., 0.4, 1.234, 2.5] {
        let map = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 1.1), turn).unwrap();
        let mut d = b.clone().into_draft();
        d.transform(&map, &doc).unwrap();
        let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let out = map.apply_vec(Vec3::X);
        let cap = |b: &Brep| {
            b.faces()
                .find(|f| f.outward_flat().is_some_and(|(_, n)| n.dot(out) > 0.99))
                .unwrap()
                .id()
        };
        let first = Motion::Offset(mm(-1. + 1e-5));
        let hair = direct::move_faces(&b, &[cap(&b)], first, cx).unwrap().body;
        let done = direct::move_faces(&hair, &[cap(&hair)], Motion::Offset(mm(-0.1)), cx).unwrap();
        let volume = (400. - 5. * 2.) * (20. - 1.1 + 1e-5);
        assert!((valid(&done.body, cx) - volume).abs() < 1e-7, "{turn}");
        assert_eq!(done.body.faces().len(), 10);
    }
}

/// Two walls that lean over the block's foot, a round of 0.5 mm between them, and a bevel along the
/// top of the first that runs out over the round, 0.03 mm short of the second wall. That wall stands
/// where the bevel's gap would close. The move is made with the bevel in place, to the body that
/// never had one.
#[test]
fn a_bevel_that_ends_just_short_of_a_wall_is_passed() {
    fn leaning(top: f64, bevel: bool, cx: &mut Cx<'_>) -> Brep {
        let past = |b: &Brep, at: Point3, n: Vec3, cx: &mut Cx<'_>| {
            let z = n.normalized().unwrap().as_vec();
            let side = if z.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            let x = z.cross(side).normalized().unwrap().as_vec();
            // The plane's own foot under the block's middle.
            let q = Point3::new(10., 10., 10.);
            let from = q + z * (at - q).dot(z) - x * 60. - z.cross(x) * 60.;
            let f = Frame::new(from, z, x).unwrap();
            let tool = scx_make::block(&f, [mm(120.); 3], cx).unwrap().body;
            scx_boolean::boolean(b, &tool, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let walls = [Vec3::new(-1., 0., 0.12), Vec3::new(0., -1., 0.2)];
        let mut b = block_at([-15.; 3], [50.; 3], cx);
        b = past(&b, Point3::ORIGIN, -Vec3::Z, cx);
        for n in walls {
            b = past(&b, Point3::ORIGIN, n, cx);
        }
        for n in [Vec3::X, Vec3::Y] {
            b = past(&b, Point3::ORIGIN + n * 20., n, cx);
        }
        let on = |p: Point3| {
            walls
                .iter()
                .all(|n| (p - Point3::ORIGIN).dot(*n).abs() < 1e-7)
        };
        let edge = b
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        };
        b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
        b = past(&b, Point3::ORIGIN + Vec3::Z * top, Vec3::Z, cx);
        if bevel {
            // The round's contact with the second wall ends at x = 2.891820 on the top.
            let at = Point3::new(2.861_82, 0., top);
            b = past(&b, at, Vec3::new(-1., 0., 1.), cx);
        }
        b
    }
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = leaning(20., true, cx);
    let cap = b
        .faces()
        .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.99))
        .unwrap()
        .id();
    let moved = direct::move_faces(&b, &[cap], Motion::Offset(mm(-0.966)), cx).unwrap();
    let plain = leaning(19.034, false, cx);
    assert_eq!(moved.body.faces().len(), plain.faces().len());
    assert!((valid(&moved.body, cx) - valid(&plain, cx)).abs() < 1e-7);
}

/// Two bevels on one cap, 1 and 0.7 wide. The cap comes in past the narrow one and a hair short of
/// the far rail of the wide one, or just past that. A body of flat faces goes from one closing to
/// the next; with the narrow bevel taken out ahead of that, the rest was refused.
#[test]
fn a_cap_that_passes_one_bevel_and_ends_at_the_next_is_moved() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let section = [
        [-10., -10.],
        [9.3, -10.],
        [10., -9.3],
        [10., 9.],
        [9., 10.],
        [-10., 10.],
    ];
    let points: Vec<Point3> = [-10., 10.]
        .iter()
        .flat_map(|&y| section.map(|[x, z]| Point3::new(x, y, z)))
        .collect();
    let mut loops = vec![(0..6).collect::<Vec<_>>(), (6..12).rev().collect()];
    loops.extend((0..6).map(|i| vec![i, i + 6, (i + 1) % 6 + 6, (i + 1) % 6]));
    let b = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    let mut caps = b
        .faces()
        .filter(|f| f.outward_flat().unwrap().1.dot(Vec3::X) > 0.99);
    let cap = caps.next().unwrap().id();
    let plane = b.face(cap).unwrap().surface();
    for d in [1. - 1e-6, 1. - 1e-9, 1., 1.4] {
        let asked = Affine::translation(Vec3::X * -d);
        let asked = plane.transformed(&asked).unwrap().0;
        for moved in [
            direct::move_faces(&b, &[cap], Motion::Offset(mm(-d)), cx),
            direct::replace_faces(&b, &[(cap, asked.clone())], cx),
        ] {
            let got = valid(&moved.unwrap().body, cx);
            assert!((got - 400. * (20. - d)).abs() < 1e-7, "{d}: {got}");
        }
    }
}

/// A small block apart from the bevelled one, in the corner its bevel left. The cap, moved in past
/// the bevel, comes nowhere near it, but taking the bevel away first would run cap and wall through
/// it or round it. The bevel stays there: with a slot over it the move is made as it is without
/// that. A block just outside the corner is in nobody's way.
#[test]
fn a_solid_in_the_corner_a_bevel_left_is_not_in_the_way() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let sizes = [0.3, 0.2, 0.3];
    let own = 0.3 * 0.2 * 0.3;
    let slot = block_at([-20., -2., 9.5], [40., 5., 5.], cx);
    let past = block_at([30.; 3], [1.; 3], cx);
    for (cut, slotted, left) in [
        (&past, false, 400. * 18.6),
        (&slot, true, (400. - 5. * 0.5) * 18.6),
    ] {
        for (s, clear) in [(9.8, false), (9.52, false), (10.3, true)] {
            let small = block_at([s, -5., s], sizes, cx);
            let b = bevelled(1., cut, cx);
            let b = scx_boolean::boolean(&b, &small, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body;
            assert_eq!(b.lumps().count(), 2);
            // With no slot the move is built with the bevel in place, and says that it went.
            if clear || !slotted {
                used_up(&b, 1.4, left + own, cx);
                continue;
            }
            let [cap, _] = cap_and_land(&b);
            let moved = direct::move_faces(&b, &[cap], Motion::Offset(mm(-1.4)), cx);
            let got = valid(&moved.unwrap().body, cx);
            assert!((got - left - own).abs() < 1e-7, "{s}: {got}");
            let asked = Affine::translation(Vec3::X * -1.4);
            let asked = b
                .face(cap)
                .unwrap()
                .surface()
                .transformed(&asked)
                .unwrap()
                .0;
            let put = direct::replace_faces(&b, &[(cap, asked)], cx);
            let got = valid(&put.unwrap().body, cx);
            assert!((got - left - own).abs() < 1e-7, "{s}, put there: {got}");
        }
    }
}

/// Every limit under the work reported is exhaustion: the search for a bevel, its closing and
/// the move are on one budget. A stop is a stop.
#[test]
fn a_bevel_used_up_is_on_one_budget() {
    let doc = Document::default();
    let b = {
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let slot = block_at([-20., -2., 9.5], [40., 5., 5.], cx);
        bevelled(1., &slot, cx)
    };
    let [cap, _] = cap_and_land(&b);
    let run = |limit| {
        let mut pc = PlainCx::with_budget(limit);
        direct::move_faces(&b, &[cap], Motion::Offset(mm(-1.4)), &mut pc.cx(&doc))
            .map(|m| m.report.work)
            .map_err(|e| e.kind())
    };
    let work = run(u64::MAX).unwrap();
    for limit in 0..work {
        let got = run(limit);
        assert_eq!(got, Err(ErrorKind::Exhausted), "{limit} of {work}");
    }
    let enough = (work..2 * work).find(|&limit| run(limit).is_ok()).unwrap();
    assert!(enough - work < 32, "{enough} for {work}");
    let (settings, mut scratch, stop) =
        (scx_brep::op::Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let got = direct::move_faces(&b, &[cap], Motion::Offset(mm(-1.4)), cx);
    assert_eq!(got.err().map(|e| e.kind()), Some(ErrorKind::Cancelled));
}

fn corner_stock(r: f64, width: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let b = scx_make::block(&Frame::WORLD, [mm(20.), mm(23.), mm(17.)], cx)
        .unwrap()
        .body;
    let edge = b
        .edges()
        .find(|e| (e.start().point().z - e.end().point().z).abs() > 16.)
        .unwrap();
    let round = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&b, &[round], cx).unwrap().done.body;
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z < -0.99))
        .unwrap()
        .id();
    let arc = b
        .edges()
        .find(|e| {
            e.fins().any(|f| f.face == cap)
                && e.fins()
                    .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .unwrap();
    let chamfer = BlendAsk {
        edges: vec![arc.id()],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
        section: Section::Chord,
    };
    (scx_blend::blend(&b, &[chamfer], cx).unwrap().done.body, cap)
}

#[test]
fn the_two_stops_go_with_the_chamfer_on_an_arc() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (r, width) in [(0.45, 0.25), (2., 0.5)] {
        let (b, cap) = corner_stock(r, width, cx);
        let area = 20. * 23. - (1. - core::f64::consts::FRAC_PI_4) * r * r;
        let small = direct::move_faces(&b, &[cap], Motion::Offset(mm(0.01 - width)), cx).unwrap();
        assert_eq!(small.body.faces().len(), 10);
        assert!(
            small
                .body
                .faces()
                .any(|f| matches!(f.surface(), Surface::Cone(_)))
        );
        for depth in [width, width + 0.125] {
            let v = Vec3::Z * depth;
            let asked = b
                .face(cap)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for edit in [
                direct::move_faces(&b, &[cap], Motion::Offset(mm(-depth)), cx),
                direct::move_faces(&b, &[cap], Motion::Translate(v), cx),
                direct::replace_faces(&b, &[(cap, asked)], cx),
            ] {
                let done = edit.unwrap();
                assert_eq!(done.body.faces().len(), 7);
                assert_eq!(done.body.edges().len(), 15);
                assert_eq!(done.changes.faces.kept(cap), [cap]);
                no_tool(&done.changes);
                assert!((valid(&done.body, cx) - area * (17. - depth)).abs() < 1e-7);
                let back =
                    direct::move_faces(&done.body, &[cap], Motion::Offset(mm(depth)), cx).unwrap();
                assert_eq!(back.body.faces().len(), 7);
                assert!((valid(&back.body, cx) - area * 17.).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn the_arc_ends_at_the_same_station_on_a_turned_corner() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, cap) = corner_stock(0.45, 0.25, cx);
    let mut draft = b.edit();
    let rotation = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.42).unwrap();
    let shift = Affine::translation(Vec3::new(1000., -350., 1100.));
    draft.transform(&(shift * rotation), &doc).unwrap();
    let placed = draft.finish(&doc).unwrap().0;
    for (depth, count) in [(0.249, 10), (0.25, 7), (0.251, 7)] {
        let got = direct::move_faces(&placed, &[cap], Motion::Offset(mm(-depth)), cx).unwrap();
        let flat = direct::move_faces(&b, &[cap], Motion::Offset(mm(-depth)), cx).unwrap();
        assert_eq!(got.body.faces().len(), count);
        assert!((valid(&got.body, cx) - valid(&flat.body, cx)).abs() < 1e-7);
    }
}

/// The three faces are lost at one distance and touch, so they are told of once, on the new cap.
/// The top may move in the same edit.
#[test]
fn the_arcs_lost_faces_are_told_once() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, cap) = corner_stock(2., 0.5, cx);
    let area = 20. * 23. - (1. - core::f64::consts::FRAC_PI_4) * 4.;
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 17.).abs() < 1e-9))
        .unwrap()
        .id();
    for (picks, depth, height) in [
        (vec![cap], 0.5, 16.5),
        (vec![cap], 0.75, 16.25),
        (vec![cap, top], 0.75, 15.5),
        (vec![top, cap], 0.75, 15.5),
    ] {
        let done = direct::move_faces(&b, &picks, Motion::Offset(mm(-depth)), cx).unwrap();
        assert_eq!(done.body.faces().len(), 7);
        assert!((valid(&done.body, cx) - area * height).abs() < 1e-7);
        let [w] = &done.report.warnings[..] else {
            panic!("{depth}: {:?}", done.report.warnings)
        };
        let WarningKind::FaceUsedUp {
            at,
            after: Some(after),
            others: 2,
            ..
        } = w.kind
        else {
            panic!("{depth}: {w:?}")
        };
        assert!((after.mm() - 0.5).abs() < 1e-8);
        // at an end of the arc, on the cap it has now
        let Surface::Cylinder(c) = b.face(wall(&b)).unwrap().surface() else {
            unreachable!()
        };
        let o = c.frame().origin();
        let [x, y, z] = at.map(Mm::mm);
        assert!((z - depth).abs() < 1e-8, "{depth}: {at:?}");
        let off = [x - o.x, y - o.y].map(f64::abs);
        assert!((off[0].max(off[1]) - 2.).abs() < 1e-8 && off[0].min(off[1]) < 1e-8);
    }
}

/// A post of radius 2 and height 10 on z = 0, drawn as an arc that leaves out `gap` of a turn
/// about +x and its two tangents, which meet on that axis; its bottom, the bottom's arc and its
/// area.
fn post(gap: f64, cx: &mut Cx<'_>) -> (Brep, FaceId, EdgeId, f64) {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    let (sin, cos) = scx_num::fmath::sin_cos(0.5 * gap);
    let [o, p, q, tip] = [
        [0., 0.],
        [2. * cos, 2. * sin],
        [2. * cos, -2. * sin],
        [2. / cos, 0.],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let sides = vec![
        Segment::arc(o, p, q, Sense::Forward),
        Segment::line(q, tip),
        Segment::line(tip, p),
    ];
    let region = scx_planar::Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(10.));
    let post = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let cap = post
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .unwrap()
        .id();
    let arc = post
        .face(cap)
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| f.face == wall(&post)))
        .unwrap()
        .id();
    let area = 2. * (core::f64::consts::TAU - gap) + 4. * sin / cos;
    (post, cap, arc, area)
}

/// `post` with a chamfer of `width` on `arc`, and the chamfer's three faces.
fn stopped(post: &Brep, arc: EdgeId, width: f64, cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let chamfer = BlendAsk {
        edges: vec![arc],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
        section: Section::Chord,
    };
    let b = scx_blend::blend(post, &[chamfer], cx).unwrap().done.body;
    let new: Vec<_> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| post.face(f).is_none())
        .collect();
    assert_eq!(new.len(), 3);
    (b, new)
}

/// A chamfer nearly as deep as the radius goes with its stops, in a move and on its own: the arc
/// put back is the long way round, also where the short way is nearer the stops.
#[test]
fn a_deep_chamfer_round_most_of_a_post_closes_the_long_way() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for gap in [90_f64, 120.] {
        let (post, cap, arc, area) = post(gap.to_radians(), cx);
        for width in [0.5, 1.8] {
            let (b, new) = stopped(&post, arc, width, cx);
            let depth = width + 0.1;
            let done = direct::move_faces(&b, &[cap], Motion::Offset(mm(-depth)), cx).unwrap();
            assert_eq!(done.body.faces().len(), 5, "{gap} {width}");
            assert!((valid(&done.body, cx) - area * (10. - depth)).abs() < 1e-7);
            let whole = scx_local::delete_picks_alone(&b, &new, cx).unwrap();
            assert!((valid(&whole.body, cx) - area * 10.).abs() < 1e-7);
        }
    }
}

/// The feet of the stops and the arc between them may be in pieces, at either end or both: the
/// arc put back is still the long way round, whichever piece the run starts with.
#[test]
fn a_foot_in_pieces_does_not_turn_the_arc_put_back() {
    use scx_brep::EdgeShape;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let feet: [&[f64]; 4] = [&[], &[1.98, 1.96], &[0.21, 0.22], &[1.96, 1.1, 0.3]];
    for gap in [90_f64, 120.] {
        let (post, cap, arc, area) = post(gap.to_radians(), cx);
        let (b, new) = stopped(&post, arc, 1.8, cx);
        for upper in feet {
            for lower in feet {
                for bow in [&[][..], &[0.03], &[0.4, 0.9]] {
                    let mut cut = b.clone();
                    let off = |p: Point3| (p - Point3::ORIGIN).length();
                    for (side, at) in [(1., upper), (-1., lower)] {
                        for &r in at {
                            let foot =
                                cut.face(cap)
                                    .unwrap()
                                    .uses()
                                    .map(scx_brep::Use::edge)
                                    .find(|e| {
                                        let (p, q) = (e.start().point(), e.end().point());
                                        let [lo, hi] = [off(p).min(off(q)), off(p).max(off(q))];
                                        lo < r
                                            && r < hi
                                            && hi < 2.1
                                            && p.y * side > 0.
                                            && q.y * side > 0.
                                    });
                            let foot = foot.unwrap();
                            let EdgeShape::Curve { interval, .. } = foot.shape() else {
                                unreachable!()
                            };
                            let (p, q) = (off(foot.start().point()), off(foot.end().point()));
                            let t = interval.min() + interval.length() * (r - p) / (q - p);
                            cut = scx_local::split_edge(&cut, foot.id(), t, cx)
                                .unwrap()
                                .done
                                .body;
                        }
                    }
                    for &part in bow {
                        let edge =
                            cut.face(cap)
                                .unwrap()
                                .uses()
                                .map(scx_brep::Use::edge)
                                .find(|e| {
                                    let EdgeShape::Curve { curve, .. } = e.shape() else {
                                        return false;
                                    };
                                    matches!(curve, scx_curve::Curve::Circle(_))
                                });
                        let edge = edge.unwrap();
                        let EdgeShape::Curve { interval, .. } = edge.shape() else {
                            unreachable!()
                        };
                        let t = interval.min() + interval.length() * part;
                        cut = scx_local::split_edge(&cut, edge.id(), t, cx)
                            .unwrap()
                            .done
                            .body;
                    }
                    let whole = scx_local::delete_picks_alone(&cut, &new, cx)
                        .unwrap_or_else(|e| panic!("{gap} {upper:?} {lower:?} {bow:?}: {e:?}"));
                    assert!((valid(&whole.body, cx) - area * 10.).abs() < 1e-7);
                }
            }
        }
    }
}

/// Several separate caps on such arcs move in one edit, each with its own chamfer gone.
#[test]
fn separate_caps_on_arcs_move_together() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (one, _) = corner_stock(2., 0.5, cx);
    let area = 20. * 23. - (1. - core::f64::consts::FRAC_PI_4) * 4.;
    let mut b = one.clone();
    for n in 1..=4_u8 {
        if n > 1 {
            let mut next = one.edit();
            let shift = Affine::translation(Vec3::X * (30. * f64::from(n - 1)));
            next.transform(&shift, &doc).unwrap();
            let next = next.finish(&doc).unwrap().0;
            let mut all = b.edit();
            all.append(&next).unwrap();
            b = all.finish(&doc).unwrap().0;
        }
        let caps: Vec<_> = b
            .faces()
            .filter(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(caps.len(), usize::from(n));
        let by = Motion::Offset(mm(-0.75));
        let done = direct::move_faces(&b, &caps, by, cx).unwrap();
        assert_eq!(done.body.faces().len(), 7 * caps.len());
        let right = area * 16.25 * f64::from(n);
        assert!((valid(&done.body, cx) - right).abs() < 1e-7 * f64::from(n));
        for &cap in &caps {
            assert_eq!(done.changes.faces.kept(cap), [cap]);
        }
    }
}

/// A check for the fault seen, the wall cut by its bevel alone: only a lower limit on the volume.
#[test]
fn an_inward_turn_is_not_the_intersection_of_a_wall_and_its_bevel() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for foot in [true, false] {
        let (height, base, radii, z) = if foot {
            (1., 4., [3.4, 2.5], 0.)
        } else {
            (3., 0., [2.3, 0.], 3.)
        };
        let neck = scx_make::cylinder(&frame(0., 0., base), mm(2.5), mm(height), cx)
            .unwrap()
            .body;
        let cone = scx_make::cone(&frame(0., 0., z), radii.map(mm), mm(4.), cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&neck, &cone, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let side = wall(&b);
        let before = valid(&b, cx);
        for by in [Vec3::X, Vec3::new(-0.6, 0.8, 0.)] {
            // The narrow move retains the complete ledge or neck.
            let small = direct::move_faces(&b, &[side], Motion::Translate(by * 0.1), cx).unwrap();
            let v = valid(&small.body, cx);
            if foot {
                assert!(v > before);
            } else {
                assert!((v - before).abs() < 1e-7);
            }
            // Even when a change of topology is beyond ordinary
            // replacement, clipping the base to the cone is never valid.
            if let Ok(out) = direct::move_faces(&b, &[side], Motion::Translate(by * 0.3), cx) {
                let v = valid(&out.body, cx);
                assert!(v >= before - 1e-7);
            }
        }
    }
}
