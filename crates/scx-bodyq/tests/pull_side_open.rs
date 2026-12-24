// Written for solidcorex. Apache-2.0.
//! What `scx_bodyq::pull_side_facts` says of a net and a face it shares an edge with when it does
//! not list the two as tangent: nothing where an angle is proved, and the edge, with why, where it
//! could not be told.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::along_common;

use along_common::{
    Leaf, between, leaves_on_a_line, plane_beside_a_tilt_in_the_middle, plane_into_bezier,
    plane_into_bezier_in, tangency,
};
use scx_bodyq::{
    Pull, PullFacts, Tangency, Unresolved, UnresolvedFace, nurbs_twin_of, pull_side_facts,
};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// The angle a net is held to.
const SMOOTH: f64 = 4.472_136e-4;

/// A profile that leaves the floor level.
const LEVEL: [[f64; 2]; 3] = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]];

fn facts(b: &Brep) -> Vec<PullFacts> {
    let pull = Pull {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
        on_plane: 1e-9,
    };
    pull_side_facts(b, &pull, &mut Budget::new(200_000), &Stop::new()).unwrap()
}

/// The faces `face` is told to be tangent to, and what is open about it.
fn of(all: &[PullFacts], face: FaceId) -> (Vec<FaceId>, &[UnresolvedFace]) {
    let f = all.iter().find(|f| f.face == face).unwrap();
    assert!(f.tangent.iter().all(|t| t.shares_edge));
    (f.tangent.iter().map(|t| t.face).collect(), &f.unresolved)
}

fn other(b: &Brep, face: FaceId) -> FaceId {
    b.faces().find(|f| f.id() != face).unwrap().id()
}

/// A smooth edge whose pcurve is one line is tangent; the same line in 1100 pieces takes more
/// than an edge is given, and the pair is open at both faces, not cleared.
#[test]
fn a_smooth_edge_in_too_many_pieces_is_open_and_not_cleared() {
    let (b, _, net) = plane_into_bezier_in(&LEVEL, 1);
    let floor = other(&b, net);
    let all = facts(&b);
    assert_eq!(of(&all, net), (vec![floor], &[][..]));
    assert_eq!(of(&all, floor), (vec![net], &[][..]));

    let (b, edge, net) = plane_into_bezier_in(&LEVEL, 1100);
    let floor = other(&b, net);
    let all = facts(&b);
    for (f, face) in [(net, floor), (floor, net)] {
        let why = Unresolved::Ceiling;
        assert_eq!(
            of(&all, f),
            (vec![], &[UnresolvedFace { face, edge, why }][..])
        );
    }
    // it is smooth: asked with the work it needs, it is proved
    let told = tangency(&b, edge, SMOOTH);
    assert!(matches!(told, Tangency::Tangent { .. }), "{told:?}");
}

/// Two faces smooth along their edge but for a 128th of a millimetre in its middle, where they
/// meet at up to 0.01: an angle is proved, so the pair is neither tangent nor open. Level there
/// too, it is tangent.
#[test]
fn a_kink_inside_an_edge_is_an_angle_and_not_open() {
    for (slope, tangent) in [(0.01, false), (0.0, true)] {
        let (b, _, net) = plane_beside_a_tilt_in_the_middle(slope);
        let floor = other(&b, net);
        let all = facts(&b);
        for (f, g) in [(net, floor), (floor, net)] {
            let with = if tangent { vec![g] } else { vec![] };
            assert_eq!(of(&all, f), (with, &[][..]), "{slope}");
        }
    }
}

/// A net that meets the floor all along at the very angle it is held to can not be told.
#[test]
fn an_angle_at_the_bound_is_open() {
    let rise = 2.0 * fmath::tan(SMOOTH);
    let (b, edge, net) = plane_into_bezier(&[[0.0, 0.0], [2.0, rise]]);
    let all = facts(&b);
    let (with, open) = of(&all, net);
    assert!(with.is_empty());
    let [o] = open else { panic!("{open:?}") };
    assert_eq!((o.face, o.edge), (other(&b, net), edge));
    assert!(matches!(o.why, Unresolved::Undecided { .. }), "{o:?}");
}

/// A cone's end as a net: a net and a cone are not read across the rim they share, and that is
/// said at both.
#[test]
fn a_net_beside_a_cone_is_not_read() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let cone = made::cone(&Frame::WORLD, [mm(5.0), mm(3.0)], mm(4.0), &doc)
        .unwrap()
        .body;
    let is_end = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let end = cone.faces().find(is_end).unwrap().id();
    let b = nurbs_twin_of(&cone, &[end]).unwrap().body;
    let is_cone = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cone(_));
    let wall = b.faces().find(is_cone).unwrap().id();
    let all = facts(&b);
    let why = Unresolved::NotRead;
    for (f, face) in [(end, wall), (wall, end)] {
        let want: Vec<UnresolvedFace> = between(&b, f, face)
            .into_iter()
            .map(|edge| UnresolvedFace { face, edge, why })
            .collect();
        assert!(!want.is_empty());
        assert_eq!(of(&all, f), (vec![], &want[..]));
    }
}

/// The six orders of three.
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// A tee: leaf 0 stands on the line and leaves 1 and 2 run level into one another across it.
/// `net` says which are nets, `whole` whether the standing one runs along all of the line. The
/// leaves are written in `order`; returns the shared edges and the faces of leaves 0, 1 and 2.
fn tee(order: [usize; 3], net: [bool; 3], whole: bool) -> (Brep, [EdgeId; 2], [FaceId; 3]) {
    let leaf = |k: usize| Leaf {
        way: [[0.0, 1.0], [-1.0, 0.0], [1.0, 0.0]][k],
        net: net[k],
        whole: whole || k != 0,
    };
    let (b, line, faces) = leaves_on_a_line(&order.map(leaf));
    let at = |k: usize| faces[order.iter().position(|&o| o == k).unwrap()];
    (b, line, [at(0), at(1), at(2)])
}

/// On an edge of three faces every pair with a net in it is open, at both faces and once: also
/// the pair that has not the first net the search comes to. Every order the faces are written
/// in, every choice of nets.
#[test]
fn every_pair_with_a_net_on_an_edge_of_three_faces_is_open() {
    let why = Unresolved::NotRead;
    for order in ORDERS {
        for nets in 1..8 {
            let net = [0, 1, 2].map(|k| (nets >> k) & 1 == 1);
            let (b, line, at) = tee(order, net, true);
            assert!(line.iter().all(|&e| b.edge(e).unwrap().fins().len() == 3));
            let all = facts(&b);
            for k in 0..3 {
                let mut want: Vec<UnresolvedFace> = (0..3)
                    .filter(|&j| j != k && (net[j] || net[k]))
                    .flat_map(|j| line.map(|edge| (at[j], edge)))
                    .map(|(face, edge)| UnresolvedFace { face, edge, why })
                    .collect();
                want.sort_by_key(|o| (o.face, o.edge));
                let got = of(&all, at[k]);
                assert_eq!(got, (vec![], &want[..]), "{order:?} {net:?} {k}");
            }
        }
    }
}

/// The same with the standing leaf on half of the line: the level two share the other half
/// alone, are proved smooth along it, and are no longer open on the edge of three.
#[test]
fn a_pair_on_an_edge_of_three_faces_is_tangent_by_another_edge() {
    let why = Unresolved::NotRead;
    for order in ORDERS {
        for net in [[true, true, false], [true, false, true], [true; 3]] {
            let (b, [edge, own], at) = tee(order, net, false);
            assert_eq!(b.edge(own).unwrap().fins().len(), 2);
            let all = facts(&b);
            for (k, with) in [(1, 2), (2, 1)] {
                let open = [UnresolvedFace {
                    face: at[0],
                    edge,
                    why,
                }];
                let got = of(&all, at[k]);
                assert_eq!(got, (vec![at[with]], &open[..]), "{order:?} {net:?} {k}");
            }
            let mut open = [at[1], at[2]].map(|face| UnresolvedFace { face, edge, why });
            open.sort_by_key(|o| o.face);
            assert_eq!(of(&all, at[0]), (vec![], &open[..]), "{order:?} {net:?}");
        }
    }
}
