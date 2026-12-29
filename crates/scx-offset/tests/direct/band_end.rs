// Written for solidcorex. Apache-2.0.
//! The round of a leaning drum's rim is deleted where a cut has taken one of the two small flats
//! it ended in, so the gap runs over five faces: the drum's wall, two stops, the cap and the cut.
//! The sharp rim comes back between the wall and the cap (row PF11365: it was drawn between the
//! two stops, across the body and out of it).
//! Beside it, what else a deletion on such a drum closes over.
use super::bar::in_both;
use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_offset::{Join, offset_faces};

/// The block cut by the drum, before any round: each slice square to Y is a rectangle cut by a
/// rectangle, integrated over Y.
const STOCK: f64 = 5_809.175_447_6;

/// A block of 20 by 23.75 by 19 about the origin cut to a drum of radius `r`, 17 long about `centre`,
/// that leans by `lean` along `way`, X or Y.
fn drum_in_block((lean, way): (f64, Vec3), centre: Point3, r: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(lean);
    let axis = Vec3::Z * c - way * s;
    let at = Frame::new(centre - axis * 8.5, axis, way * c + Vec3::Z * s).unwrap();
    let drum = scx_make::cylinder(&at, mm(r), mm(17.), cx).unwrap().body;
    let sides = [mm(20.), mm(23.75), mm(19.)];
    let block = scx_make::block(&frame(-10., -11.875, -9.5), sides, cx)
        .unwrap()
        .body;
    boolean(&block, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

/// The drum's rim rounded, `tool` taken off where one of the flats is, and the round deleted:
/// a sound solid with the volume `STOCK` less `taken`, and the faces, edges and vertices of the
/// stock with the same cut and no round.
fn comes_back_sharp(tool: impl Fn(&mut Cx<'_>) -> Brep, taken: f64) {
    in_both(|cx| {
        let stock = drum_in_block((0.05, Vec3::X), Point3::new(0.5, 2., 0.4), 10.6, cx);
        let corner = Point3::new(0.075, 11.85, 8.89);
        // the round of the arc from the corner to the far wall, and its small flat at the corner
        let to_the_wall = |e: &scx_brep::Edge<'_>| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter().any(|p| p.x < -9. && p.z > 5.) && ends.iter().any(|p| p.y > 11.8)
        };
        let (rounded, round, flat) = stock
            .edges()
            .filter(to_the_wall)
            .find_map(|e| {
                let ask = BlendAsk {
                    edges: vec![e.id()],
                    size: Size::Radius(mm(0.8)),
                    section: Section::Circle,
                };
                let b = scx_blend::blend(&stock, &[ask], cx).ok()?.done.body;
                let new = |f: &scx_brep::Face<'_>| stock.face(f.id()).is_none();
                let round = b
                    .faces()
                    .filter(new)
                    .find(|f| matches!(f.surface(), Surface::Torus(_)))?
                    .id();
                let flat = b
                    .faces()
                    .filter(new)
                    .find(|f| {
                        f.uses().count() == 3
                            && f.uses()
                                .all(|u| u.edge().start().point().distance(corner) < 0.2)
                    })?
                    .id();
                Some((b, round, flat))
            })
            .unwrap();
        let tool = tool(cx);
        let mut cut = |b: &Brep| boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let (body, want) = (cut(&rounded), cut(&stock));
        assert!(body.face(round).is_some() && body.face(flat).is_none());
        let made = direct::delete_faces(&body, &[round], cx).unwrap().body;
        let error = valid(&made, cx) - (STOCK - taken);
        assert!(error.abs() < 1e-5, "{error}");
        let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
        assert_eq!(counts(&made), counts(&want));
    });
}

#[test]
fn a_rim_comes_back_sharp_where_a_hole_took_the_rounds_flat_end() {
    let hole = |cx: &mut Cx<'_>| {
        scx_make::cylinder(&frame(0.075, 11.85, 7.9), mm(0.3), mm(2.), cx)
            .unwrap()
            .body
    };
    comes_back_sharp(hole, 0.154_691_987);
}

#[test]
fn a_rim_comes_back_sharp_where_a_notch_took_the_rounds_flat_end() {
    let notch = |cx: &mut Cx<'_>| {
        let sides = [mm(0.8), mm(0.8), mm(2.)];
        scx_make::block(&frame(-0.325, 11.45, 7.9), sides, cx)
            .unwrap()
            .body
    };
    comes_back_sharp(notch, 0.336_385_240);
}

/// The block's side is deleted beside a chamfer between it and the drum. The chamfer's plane runs on
/// to the drum's far side, and the two caps with it. The band that does so was not found, for the edge
/// between chamfer and cap already ends on the drum; another closed, crossed. The volume is the drum
/// between the block's other sides less the segment past the chamfer's plane.
#[test]
fn a_side_deleted_beside_a_chamfer_ends_on_the_drum_past_it() {
    in_both(|cx| {
        let stock = drum_in_block((0.2, Vec3::Y), Point3::new(0.5, 0.5, 0.4), 12.5, cx);
        let straight = |e: &scx_brep::Edge<'_>| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter().all(|p| (p.x - 10.).abs() < 1e-6 && p.y < 0.)
                && (ends[0].z - ends[1].z).abs() > 10.
        };
        let edge = stock.edges().find(straight).unwrap().id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        };
        let body = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
        let side = body
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| (u.edge().start().point().x - 10.).abs() < 1e-6)
            })
            .unwrap()
            .id();
        let made = direct::delete_faces(&body, &[side], cx).unwrap().body;
        let error = valid(&made, cx) - 7_618.746_460;
        assert!(error.abs() < 1e-5, "{error}");
    });
}

/// The straight edge between the drum's leaning cap and the block's top is rounded, and the round
/// deleted. At some radii the cap, a support of the round, was read as the round's end and went with
/// it, for the arcs the round ends in leave the cap smoothly. The stock comes back, by its volume.
#[test]
fn a_round_deleted_leaves_the_cap_it_stands_on() {
    in_both(|cx| {
        for (way, centre, r, volume, sizes) in [
            (
                Vec3::X,
                Point3::new(0.5, 0.5, 0.4),
                12.5,
                7_258.928_796,
                [0.5, 0.8],
            ),
            (
                Vec3::Y,
                Point3::new(0.5, 2., 0.4),
                10.6,
                5_729.373_522,
                [2.4, 2.5],
            ),
        ] {
            let stock = drum_in_block((0.2, way), centre, r, cx);
            let on_top = |e: &scx_brep::Edge<'_>| {
                let [a, b] = [e.start().point(), e.end().point()];
                let inside = |p: Point3| p.to_vec().dot(way) > 0. && p.to_vec().dot(way) < 9.;
                a.z.min(b.z) > 9.4 && (a - b).dot(way).abs() < 1e-6 && inside(a)
            };
            let edge = stock.edges().find(on_top).unwrap().id();
            for size in sizes {
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(mm(size)),
                    section: Section::Circle,
                };
                let body = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
                let new = |f: &scx_brep::Face<'_>| stock.face(f.id()).is_none();
                let round = body.faces().find(new).unwrap().id();
                let made = direct::delete_faces(&body, &[round], cx).unwrap().body;
                let error = valid(&made, cx) - volume;
                assert!(error.abs() < 1e-5, "{size}: {error}");
                assert_eq!(made.faces().count(), stock.faces().count(), "{size}");
            }
        }
    });
}

/// Along this drum's cap one band alone could close the round's gap, and the body it leaves has a face
/// that the check finds at fault (row PF11418). The round is refused by name until that band is told
/// from a right one, on whichever side of its support rounding puts the round's last arcs. The rounds
/// are made under Sample, and deleted under either.
#[test]
fn a_round_deleted_is_refused_where_one_band_alone_could_close_it() {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let stock = drum_in_block((-0.2, Vec3::X), Point3::new(0.5, 2., 0.4), 10.6, cx);
    let on_top = |e: &scx_brep::Edge<'_>| {
        let [a, b] = [e.start().point(), e.end().point()];
        // the drum's wall runs between the same two corners
        let flat = |f: FaceId| matches!(stock.face(f).unwrap().surface(), Surface::Plane(_));
        a.z.min(b.z) > 9.4 && (a.x - b.x).abs() < 1e-6 && e.fins().all(|f| flat(f.face))
    };
    let edge = stock.edges().find(on_top).unwrap().id();
    let rounded = [0.5, 0.8, 1.3].map(|size| {
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(size)),
            section: Section::Circle,
        };
        let made = scx_blend::blend(&stock, &[ask], cx);
        let body = made.unwrap_or_else(|e| panic!("{size}: {e:?}")).done.body;
        // the round itself, and not the small piece it ends in
        let new = |f: &scx_brep::Face<'_>| stock.face(f.id()).is_none();
        let round = body.faces().filter(new).max_by_key(|f| f.uses().count());
        let round = round.unwrap().id();
        (size, body, round)
    });
    in_both(|cx| {
        for (size, body, round) in &rounded {
            let refused = direct::delete_faces(body, &[*round], cx).unwrap_err();
            let faces = vec![*round];
            let why = scx_local::DeleteUnsupported::Ambiguous { faces };
            let named = scx_offset::OffsetError::Local(why.into());
            assert_eq!(refused, named, "{size}");
        }
    });
    // a grant too short to find that out says so, and never builds the body
    let ask = |body: &Brep, round: FaceId, limit: u64| {
        let made = direct::delete_faces(body, &[round], &mut PlainCx::with_budget(limit).cx(&doc));
        made.map(|_| ()).unwrap_err()
    };
    for (size, body, round) in &rounded {
        let spent = |limit: u64| match ask(body, *round, limit) {
            scx_offset::OffsetError::Local(e) if e.spent() => true,
            scx_offset::OffsetError::Local(scx_local::LocalError::Unsupported(_)) => false,
            e => panic!("{size} on {limit}: {e:?}"),
        };
        assert!(spent(0) && spent(1), "{size}");
        // every grant from none up to the first power of two that is enough
        let mut enough = 1;
        while spent(enough) {
            enough *= 2;
            assert!(enough < 1 << 20, "{size}");
        }
        for limit in 0..enough.min(400) {
            spent(limit);
        }
    }
}

/// A drum's wall is moved in with the round on its lower rim, and the round deleted then (row PF10396).
/// The stop's edge with the cap crosses the wall twice, about as far from the gap on either side, and
/// the nearer crossing was the far corner: the faces crossed. The body is the drum with the wall moved
/// and no round.
#[test]
fn a_round_deleted_after_its_wall_moved_ends_at_the_near_corner() {
    in_both(|cx| {
        let (s, c) = scx_num::fmath::sin_cos(0.7);
        let lean = (-0.02, Vec3::X * c + Vec3::Y * s);
        let stock = drum_in_block(lean, Point3::new(0.5, 2., 0.4), 10.6, cx);
        let curved = |b: &Brep, f: FaceId| {
            let s = b.face(f).unwrap().surface();
            !matches!(s, Surface::Plane(_))
        };
        let lower = |e: &scx_brep::Edge<'_>| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter().all(|p| p.z < -7.)
                && ends.iter().any(|p| p.x < -9.9)
                && ends.iter().any(|p| p.y > 11.8)
                && e.fins().any(|f| curved(&stock, f.face))
        };
        let edge = stock.edges().find(lower).unwrap();
        let wall = edge.fins().map(|f| f.face).find(|&f| curved(&stock, f));
        let moved = [(wall.unwrap(), mm(-0.2))];
        let ask = BlendAsk {
            edges: vec![edge.id()],
            size: Size::Radius(mm(0.8)),
            section: Section::Circle,
        };
        let rounded = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
        let on = offset_faces(&rounded, &moved, Join::Extend, cx)
            .unwrap()
            .body;
        let round = on
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        let made = direct::delete_faces(&on, &[round], cx).unwrap().body;
        let sharp = offset_faces(&stock, &moved, Join::Extend, cx).unwrap().body;
        let error = valid(&made, cx) - valid(&sharp, cx);
        assert!(error.abs() < 1e-5, "{error}");
        assert_eq!(made.faces().count(), sharp.faces().count());
    });
}
