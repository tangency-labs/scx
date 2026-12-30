// Written for solidcorex. Apache-2.0.
//! The pairs of an edge's uses ([`scx_brep::UsePairs`], scx#3250), on bodies whose edge lies on the
//! `z` axis from 0 to 1. A use is told by the way its face leaves the edge, in degrees from `x`, so an
//! answer holds no id and no order, and the expected ones are read off the drawing: a prism over
//! `[a, a + 90]` degrees gives the pair `{a, a + 90}`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::need::Unsettled;
use scx_brep::{
    Across, Brep, Draft, EdgeGeom, EdgeId, EdgePairs, EdgeShape, EdgeUse, FaceRecord, LoopRecord,
    Piece, RegionId, ShellRecord, UseGeom, UsePairs, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{Kind, generate};

fn out(deg: f64) -> Vec3 {
    let (s, c) = match deg.rem_euclid(360.0) {
        0.0 => (0.0, 1.0),
        90.0 => (1.0, 0.0),
        180.0 => (0.0, -1.0),
        270.0 => (-1.0, 0.0),
        d => fmath::sin_cos(d.to_radians()),
    };
    Vec3::new(c, s, 0.0)
}

fn block(at: Point3, x: Vec3, z: Vec3, size: [f64; 3]) -> Brep {
    let at = Frame::new(at, z, x).unwrap();
    with_cx(|cx| scx_make::block(&at, size.map(mm), cx))
        .unwrap()
        .body
}

/// A block by its least corner.
fn slab(lo: [f64; 3], size: [f64; 3]) -> Brep {
    block(Point3::new(lo[0], lo[1], lo[2]), Vec3::X, Vec3::Z, size)
}

/// The square prism of side 1 over `[deg, deg + 90]` with a corner on the axis, `z` from 0 to 1.
fn prism(deg: f64) -> Brep {
    block(Point3::ORIGIN, out(deg), Vec3::Z, [1.0; 3])
}

/// The same prism, made from its other end.
fn hung(deg: f64) -> Brep {
    let top = Point3::new(0.0, 0.0, 1.0);
    block(top, out(deg + 90.0), Vec3::Z * -1.0, [1.0; 3])
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn add(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

/// The edges on the axis.
fn on_axis(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()]
                .iter()
                .all(|&t| fmath::hypot(curve.point(t).x, curve.point(t).y) < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn read(b: &Brep) -> UsePairs<'_> {
    UsePairs::read(b, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The ways, in degrees, in which the faces of a set of uses leave the edge.
type Ways = BTreeSet<i64>;
/// Each pair: its ways, what lies between, and the ways of all uses of its piece.
type Told = BTreeSet<(Ways, String, Option<Ways>)>;

/// What `pairs` says of `edge`, free of ids and order.
fn told(pairs: &UsePairs<'_>, b: &Brep, edge: EdgeId) -> Told {
    let list = match pairs.of(edge).unwrap() {
        EdgePairs::Pairs(list) => list,
        other => panic!("{other:?}"),
    };
    let e = b.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a line");
    };
    let mid = interval.mid();
    let along = curve.tangent_dir(mid, Approach::Above).unwrap().as_vec();
    let way = |fin: scx_brep::Fin| {
        let u = e.uses().find(|u| u.fin() == fin).unwrap();
        let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
            panic!("a pcurve");
        };
        let n = (u.face().surface()).normal(on.point(mid), [Approach::Above; 2]);
        let d = n.unwrap().as_vec().cross(along) * fin.sense.sign();
        #[allow(clippy::cast_possible_truncation)]
        let deg = fmath::atan2(d.y, d.x).to_degrees().round() as i64;
        deg.rem_euclid(360)
    };
    let mut held: BTreeMap<Piece, Ways> = BTreeMap::new();
    let mut uses = 0;
    for p in &list {
        for f in [Some(p.first), p.second].into_iter().flatten() {
            uses += 1;
            if let Some(piece) = p.piece {
                held.entry(piece).or_default().insert(way(f));
            }
        }
    }
    assert_eq!(uses, e.fins().len(), "every use once");
    (list.iter())
        .map(|p| {
            let ways = [Some(p.first), p.second].into_iter().flatten().map(way);
            let piece = p.piece.map(|x| held[&x].clone());
            (ways.collect(), format!("{:?}", p.across), piece)
        })
        .collect()
}

/// The only answer of every edge on the axis, `n` of them.
fn answer(b: &Brep, n: usize) -> Told {
    let pairs = read(b);
    let mut all: Vec<Told> = (on_axis(b).iter()).map(|&e| told(&pairs, b, e)).collect();
    assert_eq!(all.len(), n);
    let first = all.pop().unwrap();
    assert!(all.iter().all(|x| *x == first), "{all:?} {first:?}");
    first
}

/// Pairs across `between`, each list of them on one piece.
fn want(across: Across, pieces: &[&[[i64; 2]]]) -> Told {
    let mut out = Told::new();
    for pairs in pieces {
        let all: Ways = pairs.iter().flatten().copied().collect();
        let name = format!("{across:?}");
        out.extend((pairs.iter()).map(|p| (Ways::from(*p), name.clone(), Some(all.clone()))));
    }
    out
}

/// A sheet's pair and the uses that stand alone.
fn sheets(pair: [i64; 2], alone: &[i64]) -> Told {
    let one = |w: Ways| (w, "Sheet".to_owned(), None);
    core::iter::once(one(Ways::from(pair)))
        .chain(alone.iter().map(|&a| one(Ways::from([a]))))
        .collect()
}

/// `b` with its edge on the axis cut in three.
fn divided(b: &Brep) -> Brep {
    let e = on_axis(b)[0];
    let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
        panic!("a line");
    };
    let at = [0.3, 0.55].map(|t| interval.min() + t * (interval.max() - interval.min()));
    let mut d = b.edit();
    d.split_edge_at(e, &at).unwrap();
    d.finish(&doc()).unwrap().0
}

/// `b` answers `told`, and so it does with the edge divided, numbered anew, and written and read.
fn answers(b: &Brep, told: &Told, case: &str) {
    assert_eq!(answer(b, 1), *told, "{case}");
    assert_eq!(answer(&divided(b), 3), *told, "{case}, divided");
    assert_eq!(answer(&b.compact().0, 1), *told, "{case}, compact");
    saved(b, case);
}

/// Every edge of `b` has the very same answer, names and order included, once written and read, as bytes
/// and as text.
fn saved(b: &Brep, case: &str) {
    let limits = scx_record::Limits::default;
    let bytes = scx_record::encode(b).unwrap();
    let text = scx_record::write_text(b).unwrap();
    let pairs = read(b);
    for back in [
        scx_record::decode(&bytes, &doc(), limits()).unwrap(),
        scx_record::read_text(&text, &doc(), limits()).unwrap(),
    ] {
        let again = read(&back);
        assert_eq!(again.owed(), pairs.owed(), "{case}");
        for e in b.edges() {
            assert_eq!(again.of(e.id()), pairs.of(e.id()), "{case}, read back");
        }
    }
}

/// The uses of `edge`, by their faces' ids: what an answer without pairs lists.
fn by_face(b: &Brep, edge: EdgeId) -> Vec<scx_brep::Fin> {
    let mut uses: Vec<_> = b.edge(edge).unwrap().fins().collect();
    uses.sort_by_key(|f| (f.face, f.sense == Sense::Reversed));
    uses
}

fn tied(b: &Brep, edge: EdgeId) -> EdgePairs {
    let uses = by_face(b, edge);
    EdgePairs::Tied { uses }
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    (orders(n - 1).into_iter())
        .flat_map(|o| {
            (0..n).map(move |at| {
                let mut o = o.clone();
                o.insert(at, n - 1);
                o
            })
        })
        .collect()
}

#[test]
fn two_blocks_that_touch_are_two_pieces_with_a_pair_each() {
    let told = want(Across::Material, &[&[[0, 90]], &[[180, 270]]]);
    for (a, b) in [
        (prism(0.0), prism(180.0)),
        (hung(0.0), prism(180.0)),
        (prism(0.0), hung(180.0)),
        (hung(0.0), hung(180.0)),
    ] {
        answers(&add(&a, &b), &told, "first on second");
        answers(&add(&b, &a), &told, "second on first");
    }
}

#[test]
fn a_block_that_touches_itself_is_one_piece() {
    // two posts on one plate
    let plate = slab([-2.0, -2.0, -1.0], [4.0, 4.0, 1.0]);
    let told = want(Across::Material, &[&[[0, 90], [180, 270]]]);
    let (a, b) = (prism(0.0), hung(180.0));
    answers(&add(&add(&plate, &a), &b), &told, "plate first");
    answers(&add(&add(&b, &a), &plate), &told, "plate last");
}

#[test]
fn two_pockets_that_touch_are_paired_across_the_material_between_them() {
    let plate = slab([-2.0, -2.0, -1.0], [4.0, 4.0, 2.0]);
    let told = want(Across::Material, &[&[[90, 180], [270, 0]]]);
    let (a, b) = (prism(0.0), prism(180.0));
    answers(&cut(&cut(&plate, &a), &b), &told, "one by one");
    answers(&cut(&cut(&plate, &b), &a), &told, "the other first");
    answers(&cut(&plate, &add(&a, &b)), &told, "at once");
}

/// A wedge of 45 degrees over `[deg, deg + 45]`.
fn wedge(deg: f64) -> Brep {
    op(&prism(deg), &prism(deg - 45.0), BooleanOp::Intersect)
}

#[test]
fn three_blocks_round_one_edge_are_three_pieces() {
    let parts = [wedge(0.0), wedge(120.0), wedge(240.0)];
    let told = want(
        Across::Material,
        &[&[[0, 45]], &[[120, 165]], &[[240, 285]]],
    );
    for o in orders(3) {
        let body = add(&add(&parts[o[0]], &parts[o[1]]), &parts[o[2]]);
        answers(&body, &told, &format!("{o:?}"));
    }
}

/// A blind hole whose corner touches the block's side `y = 0` from inside, on the axis: the side is one
/// face, on both sides of the edge.
fn touched_side() -> Brep {
    let body = slab([-4.0, -4.0, -2.0], [8.0, 4.0, 5.0]);
    cut(&body, &prism(225.0))
}

#[test]
fn a_face_on_both_sides_of_the_edge_is_paired_across_the_space() {
    let told = want(Across::Space, &[&[[0, 180], [225, 315]]]);
    answers(&touched_side(), &told, "hole");
}

#[test]
fn an_edge_of_two_uses_names_the_touching_piece_it_lies_on() {
    let body = add(&prism(0.0), &prism(180.0));
    let axis = on_axis(&body)[0];
    let limits = scx_record::Limits::default();
    let back = scx_record::decode(&scx_record::encode(&body).unwrap(), &doc(), limits).unwrap();
    for b in [&body, &back] {
        let pairs = read(b);
        // the pieces of the edges in the quadrant of the one block, and of the other
        let mut pieces = [BTreeSet::new(), BTreeSet::new()];
        for e in b.edges().filter(|e| e.id() != axis) {
            let Some(EdgePairs::Pairs(p)) = pairs.of(e.id()) else {
                panic!("two uses");
            };
            assert_eq!((p.len(), p[0].across), (1, Across::Material));
            let mid = e.middle().unwrap();
            pieces[usize::from(mid.x + mid.y < 0.0)].insert(p[0].piece.unwrap());
        }
        assert!(pieces.iter().all(|p| p.len() == 1), "{pieces:?}");
        assert!(pieces[0].is_disjoint(&pieces[1]));
        // the shared edge's pairs name the same two
        let Some(EdgePairs::Pairs(p)) = pairs.of(axis) else {
            panic!("two pairs");
        };
        let named: BTreeSet<Piece> = p.iter().map(|p| p.piece.unwrap()).collect();
        assert_eq!(named, &pieces[0] | &pieces[1]);
    }
    saved(&body, "two blocks");
}

#[test]
fn each_piece_is_paired_by_itself() {
    // a block stands on the touched side with its own edge on the line: its wedge stays a pair, while
    // the side below it meets itself across it
    let mut told = want(Across::Space, &[&[[0, 180], [225, 315]]]);
    told.extend(want(Across::Material, &[&[[45, 135]]]));
    let (a, b) = (touched_side(), prism(45.0));
    answers(&add(&a, &b), &told, "block last");
    answers(&add(&b, &a), &told, "block first");
}

/// A sheet of side 1 from the axis outwards at `deg`; `turned`, its edges and its face the other way.
fn sheet(deg: f64, turned: bool) -> Brep {
    let p = |r: f64, z: f64| Point3::ORIGIN + out(deg) * r + Vec3::Z * z;
    let mut c = [p(0.0, 0.0), p(0.0, 1.0), p(1.0, 1.0), p(1.0, 0.0)];
    if turned {
        c = [c[1], c[0], c[3], c[2]];
    }
    let mut d = Draft::new();
    let vs = c.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut uses = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let e = edge(&mut d, line(c[i], c[j]), [vs[i], vs[j]]);
        uses.push((e, Sense::Forward));
    }
    let (x, y) = (c[1] - c[0], c[3] - c[0]);
    let plane = Plane::new(Frame::new(c[0], x.cross(y), x).unwrap());
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    face(&mut d, Surface::Plane(plane), shell, uses);
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn edge(d: &mut Draft, curve: Curve, ends: [scx_brep::VertexId; 2]) -> EdgeId {
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
        .unwrap()
}

fn face(d: &mut Draft, on: Surface, shell: scx_brep::ShellId, uses: Vec<(EdgeId, Sense)>) {
    let uses = (uses.into_iter())
        .map(|(e, s)| EdgeUse::new(e, s, UseGeom::Point(Point2::ORIGIN)))
        .collect();
    let f = FaceRecord::new(on, [shell, shell], vec![LoopRecord::new(uses)]);
    let f = d.add_face(f).unwrap();
    d.write_pcurves(f, &doc()).unwrap();
}

/// What is asked of the sheets at `degs` sewn in every order, some of them turned over.
fn sewn(degs: &[f64], ask: impl Fn(&Brep, &str)) {
    for o in orders(degs.len()) {
        for turned in 0..degs.len() {
            let made: Vec<Brep> = (o.iter()).map(|&i| sheet(degs[i], i < turned)).collect();
            let given: Vec<&Brep> = made.iter().collect();
            let body = with_cx(|cx| stitch(&given, Want::Sheets, cx))
                .unwrap()
                .done
                .body;
            ask(&body, &format!("{degs:?} {o:?} {turned}"));
        }
    }
}

#[test]
fn a_sheet_keeps_the_two_faces_that_run_on_straightest() {
    // however the body lies
    for by in [0, 37, 90, 211] {
        let at = |deg: i64| (deg + by).rem_euclid(360);
        #[allow(clippy::cast_precision_loss)]
        let degs = |all: &[i64]| all.iter().map(|&d| at(d) as f64).collect::<Vec<_>>();
        // a T, and a fourth sheet
        let told = sheets([at(0), at(180)], &[at(90)]);
        sewn(&degs(&[0, 90, 180]), |b, case| answers(b, &told, case));
        let told = sheets([at(0), at(180)], &[at(60), at(300)]);
        sewn(&degs(&[0, 60, 180, 300]), |b, case| answers(b, &told, case));
    }
}

#[test]
fn a_sheet_whose_faces_run_on_as_straight_in_two_ways_has_no_pairs() {
    // a cross, three even angles, and a face halfway between two others
    for degs in [
        &[0.0, 90.0, 180.0, 270.0][..],
        &[10.0, 130.0, 250.0],
        &[0.0, 40.0, 200.0],
    ] {
        sewn(degs, |b, case| {
            for b in [b, &divided(b)] {
                let pairs = read(b);
                for e in on_axis(b) {
                    assert_eq!(pairs.of(e), Some(tied(b, e)), "{case}");
                }
                saved(b, case);
            }
        });
    }
}

#[test]
fn an_edge_of_two_uses_is_a_pair_and_of_one_a_single() {
    // a round end run on from a block: the faces are tangent where they meet
    let straight = slab([-2.0, 0.0, 0.0], [2.0, 2.0, 1.0]);
    let at = Frame::new(Point3::new(0.0, 1.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let end = with_cx(|cx| scx_make::cylinder(&at, mm(1.0), mm(1.0), cx)).unwrap();
    let body = add(&straight, &end.body);
    let told = want(Across::Material, &[&[[0, 180]]]);
    answers(&body, &told, "tangent");

    let one = sheet(30.0, false);
    let single = (Ways::from([30]), "Sheet".to_owned(), None);
    answers(&one, &Told::from([single]), "one use");
    answers(
        &with_cx(|cx| stitch(&[&one, &sheet(75.0, false)], Want::Sheets, cx))
            .unwrap()
            .done
            .body,
        &sheets([30, 75], &[]),
        "two sheets",
    );
}

/// Sheets on the axis, each ruled along `z` between two Bezier curves that leave it, given by their
/// poles in `x`, `y` at `z = 0` and at `z = 1`.
fn ruled(all: &[[Vec<[f64; 2]>; 2]]) -> Brep {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let ends = [Point3::ORIGIN, Point3::new(0.0, 0.0, 1.0)];
    let at = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let axis = edge(&mut d, line(ends[0], ends[1]), at);
    for [low, high] in all {
        let lift = |poles: &[[f64; 2]], z: f64| poles.iter().map(|p| [p[0], p[1], z]).collect();
        let poles: [Vec<[f64; 3]>; 2] = [lift(low, 0.0), lift(high, 1.0)];
        let degree = low.len() - 1;
        let bezier = |degree: usize| {
            let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
            KnotVector::new(degree, knots).unwrap()
        };
        let far = [0, 1].map(|i| {
            let [x, y, z] = poles[i][degree];
            Point3::new(x, y, z)
        });
        let to = far.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let rays = [0, 1].map(|i| {
            let ray = NurbsCurve::new(bezier(degree), poles[i].clone(), None).unwrap();
            edge(&mut d, Curve::Nurbs(Arc::new(ray)), [at[i], to[i]])
        });
        let back = edge(&mut d, line(far[1], far[0]), [to[1], to[0]]);
        let net = Net::new(2, degree + 1, poles.concat()).unwrap();
        let on = NurbsSurface::new(bezier(1), bezier(degree), net, None).unwrap();
        let uses = vec![
            (axis, Sense::Forward),
            (rays[1], Sense::Forward),
            (back, Sense::Forward),
            (rays[0], Sense::Reversed),
        ];
        face(&mut d, Surface::Nurbs(Arc::new(on)), shell, uses);
    }
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

/// The straight ray from the axis at `deg`.
fn ray(deg: f64) -> Vec<[f64; 2]> {
    let d = out(deg);
    vec![[0.0, 0.0], [d.x, d.y]]
}

#[test]
fn faces_that_leave_alike_and_bend_alike_have_no_certain_order() {
    // one face at 180 degrees and two at 0: the plane `y = 0`, and `y = lift x^2 + x^3`
    let close = |lift: f64| {
        let bent = vec![
            [0.0, 0.0],
            [1.0 / 3.0, 0.0],
            [2.0 / 3.0, lift / 3.0],
            [1.0, lift + 1.0],
        ];
        ruled(&[ray(0.0), bent, ray(180.0)].map(|r| [r.clone(), r]))
    };
    let body = close(0.0);
    let axis = on_axis(&body)[0];
    let pairs = read(&body);
    let uses = by_face(&body, axis);
    let want = EdgePairs::Uncertain { edge: axis, uses };
    assert_eq!(pairs.of(axis), Some(want));
    saved(&body, "uncertain");
    // every other edge of the body is told
    for e in body.edges().filter(|e| e.id() != axis) {
        assert!(matches!(pairs.of(e.id()), Some(EdgePairs::Pairs(p)) if p.len() == 1));
    }
    // bent apart, their order is certain, but the third runs on into both as straight
    let body = close(1.0);
    let axis = on_axis(&body)[0];
    assert_eq!(read(&body).of(axis), Some(tied(&body, axis)));
}

#[test]
fn the_straightest_two_have_to_be_the_same_all_along_the_edge() {
    // against the face at 180 degrees, one that turns from 10 to 60 and one from 280 to 340
    let body = ruled(&[
        [ray(10.0), ray(60.0)],
        [ray(180.0), ray(180.0)],
        [ray(280.0), ray(340.0)],
    ]);
    let axis = on_axis(&body)[0];
    assert_eq!(read(&body).of(axis), Some(tied(&body, axis)));
    // a piece is judged by itself: near each end the one or the other is the straightest
    let parts = divided(&body);
    let pairs = read(&parts);
    let low = (on_axis(&parts).into_iter())
        .find(|&e| parts.edge(e).unwrap().middle().unwrap().z < 0.3)
        .unwrap();
    assert!(matches!(pairs.of(low), Some(EdgePairs::Pairs(p)) if p.len() == 2));
    // turning less, the same two are the straightest all along
    let body = ruled(&[
        [ray(10.0), ray(30.0)],
        [ray(180.0), ray(180.0)],
        [ray(280.0), ray(310.0)],
    ]);
    let found = read(&body).of(on_axis(&body)[0]);
    assert!(
        matches!(&found, Some(EdgePairs::Pairs(p)) if p.len() == 2),
        "{found:?}"
    );
}

#[test]
fn cells_that_share_a_wall_are_mixed_and_a_cavity_has_walls_of_its_own() {
    let made = |kind| {
        let draft = generate(kind, 1, 1).unwrap().draft;
        draft.finish(&doc()).map_err(|u| u.cause).unwrap().0
    };
    let stack = made(Kind::Stack);
    let pairs = read(&stack);
    let mut shared = 0;
    for e in stack.edges() {
        let uses = by_face(&stack, e.id());
        let mixed = pairs.of(e.id()) == Some(EdgePairs::Mixed { uses });
        assert_eq!(mixed, e.fins().len() == 3);
        shared += usize::from(mixed);
    }
    assert!(shared > 0);

    let hollow = made(Kind::Cavity);
    let pairs = read(&hollow);
    let mut pieces = BTreeSet::new();
    for e in hollow.edges() {
        let Some(EdgePairs::Pairs(p)) = pairs.of(e.id()) else {
            panic!("two uses");
        };
        pieces.insert(p[0].piece.unwrap());
    }
    assert_eq!(pieces.len(), 2);
}

#[test]
fn the_walk_is_paid_for_and_stops() {
    let body = add(&prism(0.0), &prism(180.0));
    let stop = Stop::new();
    let mut all = Budget::unlimited();
    UsePairs::read(&body, &mut all, &stop).unwrap();
    // an edge costs one and one for each of its uses at the least
    let uses: usize = body.edges().map(|e| 1 + e.fins().len()).sum();
    assert!(all.used() >= uses as u64);
    for limit in 0..all.used() {
        let got = UsePairs::read(&body, &mut Budget::new(limit), &stop);
        assert!(matches!(got, Err(Unsettled::Exhausted(x)) if x.limit == limit));
    }
    UsePairs::read(&body, &mut Budget::new(all.used()), &stop).unwrap();
    stop.set();
    let got = UsePairs::read(&body, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(Unsettled::Stopped)));
}
