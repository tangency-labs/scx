// Written for solidcorex. Apache-2.0.
//! A blend's square end read back from the body (row `PF9234`, [`scx_blend::SquareEnd`]): the last
//! piece of a blend that rolls onto the next face just before its flat, and a chain of two blends
//! that is no such thing.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Chamfer, Size, SquareEnd, square_end_at, square_ends};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, edge_at, extrude_xy, line, mm, with_cx};

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> scx_blend::BlendOptions {
    scx_blend::BlendOptions {
        ends: scx_blend::EndStyle::Square,
        ..scx_blend::BlendOptions::default()
    }
}

/// The one blend of `edges` on `b`, and its faces.
fn put(b: &Brep, edges: Vec<EdgeId>, (size, section): (Size, Section)) -> (Brep, Vec<FaceId>) {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let made = with_cx(|cx| scx_blend::blend_with(b, &[ask], &stopping(), cx)).unwrap();
    let faces = made.made.iter().map(scx_blend::MadeFace::face).collect();
    (made.done.body, faces)
}

/// Every face of `b` read as a square end.
fn read(b: &Brep) -> Vec<SquareEnd> {
    let at = |f| square_end_at(b, f, &mut Budget::unlimited(), &Stop::new()).unwrap();
    b.faces().filter_map(|f| at(f.id())).collect()
}

fn on_plane(b: &Brep, f: FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Plane(_))
}

/// A block with a notch, the notch's end wall leaning by `lean`. The bottom edge along the notch is
/// rounded by 1, and the arc the round ends in on that wall blended by 0.4. Square to the wall the
/// second blend stops at the round's contact in one piece. On the leaning wall its flat leans on the
/// contact line, so it rolls off the round onto the notch's side before the flat, and that piece is
/// told as part of the blend: its supports are the round and the wall, never the notch's side.
#[test]
fn the_last_piece_before_the_flat_is_the_blend_s() {
    for lean in [0.0, 0.06] {
        let at = Frame::new(
            Point3::new(12.0, 12.0, -2.0),
            Vec3::new(-lean, 0.0, 1.0),
            Vec3::new(1.0, 0.0, lean),
        )
        .unwrap();
        let tool = with_cx(|cx| scx_make::block(&at, [mm(25.0); 3], cx))
            .unwrap()
            .body;
        let b = cut(&block([0.0; 3], [20.0; 3]), &tool);
        let first = (Size::Radius(mm(1.0)), Section::Circle);
        let (b, round) = put(&b, vec![edge_at(&b, [16.0, 12.0, 0.0])], first);
        let ends = |f: FaceId, n: usize| b.face(f).unwrap().uses().count() == n;
        assert!(round.len() == 1 && ends(round[0], 4));
        let arc = b
            .face(round[0])
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| {
                let [p, q] = [e.start().point(), e.end().point()];
                p.x < 13.0 && q.x < 13.0
            })
            .unwrap()
            .id();
        for second in [
            (Size::Chamfer(Chamfer::Equal(mm(0.4))), Section::Chord),
            (Size::Radius(mm(0.4)), Section::Circle),
        ] {
            let case = format!("lean {lean}, {:?}", second.1);
            let (got, made) = put(&b, vec![arc], second);
            let found: Vec<SquareEnd> = read(&got)
                .into_iter()
                .filter(|e| made.contains(&e.blend))
                .collect();
            let [end] = found.as_slice() else {
                panic!("{case}: {found:?}");
            };
            assert_eq!(end.over.is_some(), lean != 0.0, "{case}: {end:?}");
            assert!(on_plane(&got, end.face), "{case}");
            assert!(!on_plane(&got, end.blend), "{case}");
            // the round, and the wall it ends on
            let wall = end.supports.iter().filter(|f| on_plane(&got, **f));
            assert_eq!(wall.count(), 1, "{case}: {end:?}");
            assert!(
                (end.at.y - 12.0).abs() < 1e-6 && (end.at.z - 1.0).abs() < 1e-6,
                "{case}: {end:?}"
            );
            assert_eq!(end.faces().count(), 1 + usize::from(lean != 0.0), "{case}");
            if let Some(last) = end.over {
                assert!(last != end.blend && !end.supports.contains(&last), "{case}");
            }
            // asked by the blend, the same end
            let own = square_ends(
                &got,
                end.blend,
                end.supports,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(own.unwrap(), [*end], "{case}");
        }
    }
}

/// A chamfer along a straight edge and on round the bend it runs smoothly into, stopped where the
/// bend ends. The two pieces meet as a blend and its last piece do, but the tip has left the first
/// one's side, so the end is the bend's own.
#[test]
fn a_blend_round_a_bend_is_no_last_piece_of_the_one_before() {
    let side = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 15.0]),
        line([10.0, 15.0], [5.0, 15.0]),
        arc([5.0, 10.0], 5.0, FRAC_PI_2, FRAC_PI_2),
        line([0.0, 10.0], [0.0, 0.0]),
    ];
    let b = extrude_xy(side, Vec::new(), 0.0, 20.0);
    let s = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let edges = vec![
        edge_at(&b, [0.0, 5.0, 20.0]),
        edge_at(&b, [5.0 - s, 10.0 + s, 20.0]),
    ];
    let size = (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord);
    let (got, made) = put(&b, edges, size);
    let found = read(&got);
    let [end] = found.as_slice() else {
        panic!("{found:?}");
    };
    assert!(made.contains(&end.blend), "{end:?}");
    assert!(matches!(
        got.face(end.blend).unwrap().surface(),
        Surface::Cone(_)
    ));
    assert_eq!(end.over, None);
    assert!((end.at - Point3::new(5.0, 15.0, 20.0)).length() < 1e-6);
    assert!((end.setbacks[0] - 1.0).abs() < 1e-6 && (end.setbacks[1] - 1.0).abs() < 1e-6);
}
