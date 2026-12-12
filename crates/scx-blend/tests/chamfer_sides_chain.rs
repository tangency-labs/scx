// Written for solidcorex. Apache-2.0.
//! A two-sided chamfer's first size kept on one side along a tangent chain
//! ([`scx_blend::sides_kept_along_chains`], the pin's `chamfer_side::sides_kept_along_chains`,
//! #24995), on the pin's notch through a rounded rim.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, Blended, Chamfer, InsertError, Size, blend, edge_faces_along, sides_kept_along_chains,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// Points along an edge: its ends and five inside.
fn along(body: &Brep, e: EdgeId) -> Vec<Point3> {
    let edge = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("edge {e:?} has no curve");
    };
    (0..=6)
        .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 6.0))
        .collect()
}

fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

fn cylinder(origin: Point3, r: f64, h: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    scx_make::cylinder(&frame, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The pin's #24995 body: a 40 across, 60 high cylinder, its top rim rounded 2, a notch of
/// 4.8 across and 20 deep cut into the rim at +y (90 degrees from the seam); and the tangent
/// chain on the notch's wall: its edge in the top face, the two on the round and the two down
/// the side (every edge of the wall but its floor's arc).
fn notched_rounded_rim() -> (Brep, Vec<EdgeId>, FaceId) {
    let c = cylinder(Point3::new(0.0, 0.0, 0.0), 20.0, 60.0);
    let rim = edge_near(&c, Point3::new(-20.0, 0.0, 60.0));
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&c, &[ask], cx)).unwrap().done.body;
    let notch = cylinder(Point3::new(0.0, 20.0, 40.0), 2.4, 20.0);
    let b = with_cx(|cx| boolean(&rounded, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = edge_near(&b, Point3::new(0.0, 17.6, 60.0));
    // the notch's wall: the face of the top edge whose points are not all at z = 60
    let wall = b
        .edge(top)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| {
            b.face(f).unwrap().uses().any(|u| {
                along(&b, u.record().edge)
                    .iter()
                    .any(|p| (p.z - 60.0).abs() > 1e-6)
            })
        })
        .unwrap();
    let chain: Vec<EdgeId> = b
        .face(wall)
        .unwrap()
        .uses()
        .map(|u| u.record().edge)
        .filter(|&e| along(&b, e).iter().any(|p| (p.z - 40.0).abs() > 1e-6))
        .collect();
    (b, chain, wall)
}

fn leans(b: &Brep, chain: &[EdgeId], up: f64) -> Vec<(EdgeId, [(FaceId, f64); 2])> {
    chain
        .iter()
        .map(|&e| {
            let dir = Vec3::new(0.0, 0.0, up);
            let pair = edge_faces_along(b, e, dir, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect()
}

/// #24995: down the side the notch's two faces are vertical and lean alike along up, so on
/// its own each side edge would take whichever face comes first. Along the chain the side is
/// carried on from the edges above: the first size on the top, the round and the outer side
/// facing up, and on the notch's wall all along facing down.
#[test]
fn a_chamfers_sides_are_kept_along_a_notch_through_a_rounded_rim() {
    let (b, chain, wall) = notched_rounded_rim();
    assert_eq!(chain.len(), 5);
    let up = leans(&b, &chain, 1.0);
    let alike = up
        .iter()
        .filter(|(_, [(_, l0), (_, l1)])| l0.abs() < 1e-12 && l1.abs() < 1e-12)
        .count();
    assert_eq!(alike, 2);
    let sides = sides_kept_along_chains(&b, &up).unwrap();
    assert!(sides.iter().all(|&f| f != wall), "{sides:?} {wall:?}");
    let sides = sides_kept_along_chains(&b, &leans(&b, &chain, -1.0)).unwrap();
    assert!(sides.iter().all(|&f| f == wall), "{sides:?} {wall:?}");
}

/// Edges that share no vertex keep each its own choice, and an edge whose leans differ sets
/// the side of one whose leans are alike, whatever their order.
#[test]
fn the_side_is_set_by_an_edge_whose_leans_differ_in_either_order() {
    let (b, chain, wall) = notched_rounded_rim();
    let mut up = leans(&b, &chain, 1.0);
    up.reverse();
    let sides = sides_kept_along_chains(&b, &up).unwrap();
    assert!(sides.iter().all(|&f| f != wall), "{sides:?}");
    // one side edge alone: no other edge to carry a side on to it, the first face
    let lone: Vec<_> = up
        .iter()
        .copied()
        .filter(|(_, [(_, l0), (_, l1)])| l0.abs() < 1e-12 && l1.abs() < 1e-12)
        .take(1)
        .collect();
    let sides = sides_kept_along_chains(&b, &lone).unwrap();
    assert_eq!(sides, vec![lone[0].1[0].0]);
}

/// Each edge's chamfer by two distances, 1 along the face `sides` gives it and 0.5 along its
/// other, as one ask per edge.
fn chamfered(
    b: &Brep,
    chain: &[EdgeId],
    d1: f64,
    d2: f64,
    up: f64,
) -> Result<Blended, InsertError> {
    let sides = sides_kept_along_chains(b, &leans(b, chain, up)).unwrap();
    let asks: Vec<BlendAsk> = chain
        .iter()
        .zip(sides)
        .map(|(&e, along)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(d1),
                second: mm(d2),
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| blend(b, &asks, cx))
}

/// The pin's #24995 end to end: the chamfer by 1 and 0.5 along the chain lies strictly
/// between the equal chamfers of 1 and of 0.5 (in each wedge the 1 x 0.5 triangle holds the
/// 0.5 x 0.5 one and lies in the 1 x 1 one), facing up or down, and the two differ. Each
/// edge's ask names its own face on the side kept, so the links' asks are one size along the
/// chain, and the chain carries that side to each link; the round-over edges' rails leave the
/// rim round across the top's tangent circle onto the top (its fence, the cylinder through it).
#[test]
fn a_chamfer_by_sides_keeps_its_sides_along_a_notch_through_a_rounded_rim() {
    let (b, chain, _) = notched_rounded_rim();
    let v = |d1: f64, d2: f64, up: f64| {
        let got = chamfered(&b, &chain, d1, d2, up)
            .unwrap_or_else(|e| panic!("{d1} / {d2}, up {up}: {e:?} ({e})"));
        assert!(solid(&got.done.body), "{d1} / {d2}, up {up}");
        vol(&got.done.body)
    };
    let (outer, inner) = (v(1.0, 1.0, 1.0), v(0.5, 0.5, 1.0));
    assert!(outer < inner, "{outer} {inner}");
    let unequal = [v(1.0, 0.5, 1.0), v(1.0, 0.5, -1.0)];
    for u in unequal {
        assert!(
            outer < u && u < inner,
            "{u} not between {outer} and {inner}"
        );
    }
    assert!(
        (unequal[0] - unequal[1]).abs() > 1e-6 * unequal[0],
        "{unequal:?}"
    );
}

/// The notch's two side edges alone, chamfered or rounded 1: they lie between the same two
/// faces (the drum and the notch's wall), the ball on the same side of each, so the band check
/// names no size for the pair (the other's ball through this one's foot is this one's own at
/// every radius); before, the sections' residue named 0.13. Both build, a solid.
#[test]
fn the_notchs_side_edges_alone_build() {
    let (b, chain, _) = notched_rounded_rim();
    let sides: Vec<EdgeId> = chain
        .iter()
        .copied()
        .filter(|&e| along(&b, e).iter().all(|p| p.z < 58.0 + 1e-9))
        .collect();
    assert_eq!(sides.len(), 2);
    let before = vol(&b);
    for (size, section) in [
        (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
        (Size::Radius(mm(1.0)), Section::Circle),
    ] {
        let ask = BlendAsk {
            edges: sides.clone(),
            size: size.clone(),
            section,
        };
        let got = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("{size:?}: {e:?}"))
            .done
            .body;
        assert!(solid(&got), "{size:?}");
        assert!(vol(&got) < before, "{size:?}");
    }
}

/// Two notches side by side, 1.22 apart round the drum: their facing side edges share the
/// drum but not their walls (two faces), so the pair is still checked, and blends of 1 are
/// refused as too large. Each fit found is built once (row `PF3038`, the pin's #27797): the
/// round's (0.627) builds and is named; the chamfer's (0.665) is refused there too (the bands
/// cross), so no size is named.
#[test]
fn facing_sides_of_two_notches_are_still_checked() {
    let c = cylinder(Point3::new(0.0, 0.0, 0.0), 20.0, 60.0);
    let yc = 391.0_f64.sqrt();
    let mut b = c;
    for x in [-3.0, 3.0] {
        let notch = cylinder(Point3::new(x, yc, 40.0), 2.4, 21.0);
        b = with_cx(|cx| boolean(&b, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let (x, y) = (0.609_828_582_457_351_2, 19.990_700_565_513_407);
    let pair = vec![
        edge_near(&b, Point3::new(-x, y, 50.0)),
        edge_near(&b, Point3::new(x, y, 50.0)),
    ];
    for (size, section, named) in [
        (
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
            Section::Chord,
            false,
        ),
        (Size::Radius(mm(1.0)), Section::Circle, true),
    ] {
        let ask = |size: Size| BlendAsk {
            edges: pair.clone(),
            size,
            section,
        };
        match with_cx(|cx| blend(&b, &[ask(size.clone())], cx)) {
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert!(pair.contains(&edge), "{size:?}: {edge:?}");
                if named {
                    assert!(fits > 0.0 && fits < 1.0, "{size:?}: {fits}");
                    with_cx(|cx| blend(&b, &[ask(Size::Radius(mm(fits)))], cx))
                        .unwrap_or_else(|e| panic!("{size:?} at {fits}: {e}"));
                } else {
                    assert!(fits == 0.0, "{size:?}: {fits}");
                }
            }
            other => panic!("{size:?}: {:?}", other.map(|g| vol(&g.done.body))),
        }
    }
}

/// The equal chamfer and the round of 1 along the whole chain, as one ask: the rails on the
/// rim round leave it across the top's tangent circle, read across that circle's fence. Each
/// builds a solid that checks clean in full, the round taking less than the chamfer, and the
/// same as the chain asked edge by edge.
#[test]
fn the_chain_chamfers_and_rounds_through_the_rounded_rim() {
    let (b, chain, _) = notched_rounded_rim();
    let before = vol(&b);
    let mut taken = Vec::new();
    for (size, section) in [
        (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
        (Size::Radius(mm(1.0)), Section::Circle),
    ] {
        let one = BlendAsk {
            edges: chain.clone(),
            size: size.clone(),
            section,
        };
        let got = with_cx(|cx| blend(&b, &[one], cx))
            .unwrap_or_else(|e| panic!("{size:?}: {e:?}"))
            .done
            .body;
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert_eq!(full.class, Class::Solid, "{size:?}");
        assert!(full.list.is_empty(), "{size:?}: {:?}", full.list);
        let each: Vec<BlendAsk> = chain
            .iter()
            .map(|&e| BlendAsk {
                edges: vec![e],
                size: size.clone(),
                section,
            })
            .collect();
        let apart = with_cx(|cx| blend(&b, &each, cx))
            .unwrap_or_else(|e| panic!("{size:?} edge by edge: {e:?}"))
            .done
            .body;
        let (v, w) = (vol(&got), vol(&apart));
        assert!((v - w).abs() <= 1e-9 * before, "{size:?}: {v} {w}");
        taken.push(before - v);
    }
    assert!(0.0 < taken[1] && taken[1] < taken[0], "{taken:?}");
}
