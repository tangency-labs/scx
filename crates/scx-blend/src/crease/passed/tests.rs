// Written for solidcorex. Apache-2.0.
//! The smooth edges a round passes (row `PF11284`): how the walk ends, what it costs, and which
//! planes are the support's own.

#![allow(clippy::panic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_num::budget::Exhausted;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use super::*;
use crate::{BlendAsk, Size};

/// Half the resolution, what the trim's lengths are held to.
const TOL: f64 = 5e-6;
/// How long the bodies are, along z.
const LONG: f64 = 30.0;

/// The body over the polygon `profile`, [`LONG`] along z.
fn prism(profile: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let at = |i: usize| {
        let [x, y] = profile[i % profile.len()];
        Point2::new(x, y)
    };
    let sides = (0..profile.len()).map(|i| Segment::line(at(i), at(i + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(LONG));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    assert_eq!(body.faces().count(), profile.len() + 2);
    body
}

/// A block with its top on y = 0 and its side on x = 0, the side in pieces one below the other:
/// each so high, and turned by so much from the one above.
fn wall(pieces: &[(f64, f64)]) -> Brep {
    let (mut down, mut turned) = (vec![[0.0, 0.0]], 0.0);
    for (high, turn) in pieces {
        turned += turn;
        let [x, y] = down[down.len() - 1];
        down.push([x + high * turned, y - high]);
    }
    let low = down[down.len() - 1][1];
    down.extend([[-50.0, low], [-50.0, 0.0]]);
    down.reverse();
    prism(&down)
}

/// The edge along z through `(x, y)`.
fn edge(body: &Brep, x: f64, y: f64) -> EdgeId {
    let q = Point3::new(x, y, 0.5 * LONG);
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-3,
        EdgeShape::Collapsed => false,
    };
    body.edges().find(on).unwrap().id()
}

/// The face the edges `a` and `b` bound.
fn between(body: &Brep, a: EdgeId, b: EdgeId) -> FaceId {
    let of = body.edge_faces(b);
    let mut both = body.edge_faces(a).into_iter().filter(|f| of.contains(f));
    both.next().unwrap()
}

/// A foot `far` down the side from the block's top edge.
fn reached(far: f64) -> Reached {
    Reached {
        start: Point3::new(0.0, 0.0, 0.0),
        dir: Vec3::Z,
        foot: Vec3::new(0.0, -far, 0.0),
        length: LONG,
        turned: None,
    }
}

/// The height of the edge a foot `far` down the side of `wall(pieces)` passes, if any.
fn passed_at(
    pieces: &[(f64, f64)],
    far: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let body = wall(pieces);
    let rounded = edge(&body, 0.0, 0.0);
    let face = between(&body, rounded, edge(&body, 0.0, -pieces[0].0));
    let from = Rounded {
        edge: rounded,
        left: &[],
        beside: &[],
    };
    let x = passed(&body, face, from, &reached(far), TOL, budget, stop)?;
    Ok(x.map(|x| body.edge(x).unwrap().start().point().y))
}

/// `ask` with a grant of exactly its work answers as it does with any, with every shorter grant
/// it is out of budget, and with the stop set it stops. The work.
fn halts<T: PartialEq + core::fmt::Debug>(
    ask: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>,
) -> (T, u64) {
    let stop = Stop::new();
    let mut free = Budget::unlimited();
    let answer = ask(&mut free, &stop).unwrap();
    let used = free.used();
    assert_eq!(ask(&mut Budget::new(used), &stop).unwrap(), answer);
    for grant in 0..used {
        let short = ask(&mut Budget::new(grant), &stop);
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{grant} of {used}: {short:?}"
        );
    }
    let set = Stop::new();
    set.set();
    let stopped = ask(&mut Budget::unlimited(), &set);
    assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    (answer, used)
}

/// A support split into many flat pieces: the walk goes over all of them to a fold in the last
/// (100 past it, a turn of 5e-7 stands 5e-5 off), or to none. No short grant and no stop clears
/// it, and twice the pieces cost twice the work.
#[test]
fn a_support_in_many_pieces_is_walked_in_even_work_and_no_halt_clears_it() {
    for fold in [5e-7, 0.0] {
        let work = [6, 12, 24].map(|n: u32| {
            let mut pieces = vec![(10.0, 0.0); n as usize];
            pieces.push((120.0, fold));
            let low = -10.0 * f64::from(n);
            let (hit, used) = halts(|b, s| passed_at(&pieces, 100.0 - low, b, s));
            assert_eq!(hit.is_some(), fold > 0.0, "{n} pieces: {hit:?}");
            assert!(hit.is_none_or(|y| (y - low).abs() < 1e-9), "{hit:?}");
            used
        });
        // each piece adds the same
        assert_eq!(work[2] - work[1], 2 * (work[1] - work[0]), "{work:?}");
    }
}

/// The face the plan names: its last candidate is its one smooth edge, or it has none.
#[test]
fn no_halt_clears_the_named_face_at_its_last_candidate() {
    let mut last = 0;
    // the smooth edge is the upper piece's low one, or the lower piece's high one
    for turned in [false, true] {
        let body = wall(&[(10.0, 0.0), (10.0, 0.0)]);
        let [top, split, foot] = [0.0, -10.0, -20.0].map(|y| edge(&body, 0.0, y));
        let rounded = if turned { foot } else { top };
        let face = between(&body, rounded, split);
        let from = Rounded {
            edge: rounded,
            left: &[],
            beside: &[],
        };
        let (hit, used) = halts(|b, s| first(&body, face, from, b, s));
        assert_eq!(hit, Some(split));
        // nothing is read past it: a use each, then up to three for each edge up to the hit
        let edges = edges_of(&body, face, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let at = edges.iter().position(|e| *e == split).unwrap() as u64;
        assert!(used <= 4 + 3 * (at + 1), "{used} for the {at}th");
        last += usize::from(
            edges
                .iter()
                .skip_while(|e| **e != split)
                .skip(1)
                .all(|e| *e == rounded),
        );
    }
    assert!(last > 0, "the smooth edge is never the last asked");
    let body = wall(&[(20.0, 0.0)]);
    let [rounded, foot] = [0.0, -20.0].map(|y| edge(&body, 0.0, y));
    let from = Rounded {
        edge: rounded,
        left: &[],
        beside: &[],
    };
    let face = between(&body, rounded, foot);
    assert_eq!(halts(|b, s| first(&body, face, from, b, s)).0, None);
}

/// What a reading that failed says: a spent budget and a stop are that, and an edge with no foot
/// on a face is not known to be sharp. A face's own seam is one, and a rim is sharp.
#[test]
fn a_reading_that_failed_is_no_sharp_join() {
    let out = Exhausted { limit: 7 };
    let got = join_of(Err(TraceError::Exhausted(out)));
    assert!(
        matches!(got, Err(InsertError::Exhausted(x)) if x == out),
        "{got:?}"
    );
    let got = join_of(Err(TraceError::Stopped));
    assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    let (edge, face) = (EdgeId::from_raw(1), FaceId::from_raw(1));
    assert_eq!(
        join_of(Err(TraceError::NoFoot { edge, face })).unwrap(),
        Join::Unread
    );
    assert!(Join::Unread.may_run_on() && !Join::Alone.may_run_on());

    let doc = Document::default();
    let [r, h] = [3.0, 5.0].map(Length::from_mm);
    let post = made::cylinder(&Frame::WORLD, r, h, &doc).unwrap().body;
    let mut joins = Vec::new();
    for e in post.edges() {
        let [a, b] = post.edge_face_pair(e.id()).unwrap();
        let join = join_at(&post, e.id(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(join, if a == b { Join::Alone } else { Join::Sharp });
        joins.push(join);
    }
    assert!(joins.contains(&Join::Alone) && joins.contains(&Join::Sharp));
}

/// A plane past a smooth edge is the support's own only where it stands within the tolerance of
/// it over all the round reaches: a coplanar piece does, a turn of 5e-7 does 2 past the edge and
/// not 119 past it, and small turns are added up, each of them within it alone.
#[test]
fn only_the_supports_own_plane_is_walked_over() {
    let at = |pieces: &[(f64, f64)], far: f64| {
        passed_at(pieces, far, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert_eq!(at(&[(20.0, 0.0), (200.0, 0.0)], 120.0), None);
    let fold = [(1.0, 0.0), (200.0, 5e-7)];
    assert_eq!(at(&fold, 3.0), None);
    let hit = at(&fold, 120.0).unwrap();
    assert!((hit + 1.0).abs() < 1e-9, "{hit}");
    // turns of 1e-7, 10 apart: the first piece past an edge stands 4.5e-6 off at the foot, within
    // half the resolution, and so would each on the one before it; the second is 8e-6 off
    let mut bent = vec![(10.0, 1e-7); 12];
    bent[0].1 = 0.0;
    assert_eq!(at(&bent, 19.0), None);
    let hit = at(&bent, 55.0).unwrap();
    assert!((hit + 20.0).abs() < 1e-9, "{hit}");
}

/// A plane tilted about the centre of a turned round is off its support at the rim of the disc it
/// reaches, on every side; its own plane is not, written from another origin.
#[test]
fn a_turned_rounds_support_is_held_over_its_whole_disc() {
    let turned = Reached {
        start: Point3::new(80.0, 0.0, 3.0),
        dir: Vec3::new(0.0, 1.0, 0.0),
        foot: Vec3::new(20.0, 0.0, 0.0),
        length: 0.0,
        turned: Some((Point3::new(0.0, 0.0, 3.0), Vec3::Z, true)),
    };
    let plane = |x: f64, y: f64, at: f64| {
        let o = Point3::new(at, at, 3.0);
        Plane::new(Frame::new(o, Vec3::new(x, y, 1.0), Vec3::X).unwrap())
    };
    let own = plane(0.0, 0.0, 0.0);
    let far = fmath::powi(2.0, 39);
    for at in [7.0, far] {
        assert!(turned.stays_on(&own, &plane(0.0, 0.0, at), TOL), "{at}");
    }
    assert!(turned.stays_on(&own, &plane(1e-8, 0.0, 0.0), TOL));
    for (x, y) in [(1e-7, 0.0), (-1e-7, 0.0), (0.0, 1e-7), (0.0, -1e-7)] {
        assert!(!turned.stays_on(&own, &plane(x, y, 0.0), TOL), "{x} {y}");
    }
    // through the centre too, from an origin far off along the plane
    for (x, y) in [(1e-7, -1e-7), (-1e-7, 1e-7)] {
        assert!(!turned.stays_on(&own, &plane(x, y, far), TOL), "{x} {y}");
    }
}

/// A fold of 2.4e-7 whose plane `y = x` stands 1.08e-5 off the support at the foot, over the whole
/// resolution (t2 1372H). With the plane's origin at `(2^39, 2^39, 0)` both ends less the origin
/// round to equal coordinates and the plain heights are 0; it is declined from either origin. The
/// support's own plane is taken wherever its origin is, and so is another way of writing it.
#[test]
fn a_fold_is_seen_from_any_origin_of_its_plane() {
    let d = fmath::powi(0.5, 21);
    let reached = Reached {
        start: Point3::new(-1.0, -1.0 + d, 0.0),
        dir: Vec3::Z,
        foot: Vec3::new(33.0, 33.0 * (1.0 - d), 0.0),
        length: 10.0,
        turned: None,
    };
    let plane = |slope: f64, at: [f64; 2]| {
        let o = Point3::new(at[0], at[1], 0.0);
        Plane::new(Frame::new(o, Vec3::new(slope, -1.0, 0.0), Vec3::Z).unwrap())
    };
    let far = fmath::powi(2.0, 39);
    let own = plane(1.0 - d, [0.0; 2]);
    for at in [0.0, far] {
        assert!(!reached.stays_on(&own, &plane(1.0, [at; 2]), TOL), "{at}");
    }
    let (o, z) = (Point3::new(far, far, 0.0), Vec3::new(1.0, -1.0, 0.0));
    let plain = [reached.start, reached.start + reached.foot].map(|p| (p - o).dot(z));
    assert_eq!(plain, [0.0; 2]);

    let near = plane(1.0 - d, [8.0, 8.0 * (1.0 - d)]);
    assert!(reached.stays_on(&own, &near, TOL));
    let own = plane(1.0 - d, [far, far * (1.0 - d)]);
    assert!(reached.stays_on(&own, &own, TOL));
}

/// The whole question on a plan, its corners and rounds paid for: the top 1.5 wide to a sharp
/// edge, the side 20 high to a fold of 5e-7, a round reaching 150 over both. The plan names the
/// top, which has no smooth edge; the side has one. No short grant and no stop clears the round.
#[test]
fn no_halt_clears_a_plans_round() {
    let body = prism(&[
        [0.0, 0.0],
        [-1.5, 0.0],
        [-1.5, -3.0],
        [-50.0, -3.0],
        [-50.0, -220.0],
        [1e-4, -220.0],
        [0.0, -20.0],
    ]);
    let [rounded, fold] = [0.0, -20.0].map(|y| edge(&body, 0.0, y));
    let top = between(&body, rounded, edge(&body, -1.5, 0.0));
    let side = between(&body, rounded, fold);
    let e = body.edge(rounded).unwrap();
    let round = Round {
        chain: 0,
        edge: rounded,
        ask: 0,
        start: Point3::new(0.0, 0.0, 0.0),
        dir: Vec3::Z,
        feet: [Vec3::new(-150.0, 0.0, 0.0), Vec3::new(0.0, -150.0, 0.0)],
        circle: None,
        equal_chamfer: None,
        ends: [e.start().id(), e.end().id()],
        faces: [top, side],
        blend: None,
        turned: None,
        walls: [None; 2],
        taper: None,
        off: [false; 2],
        floors: [None; 2],
        note: None,
        arcs: Vec::new(),
        across: Vec::new(),
        beside: Vec::new(),
        landed: <[_; 2]>::default(),
    };
    let asks = [BlendAsk {
        edges: vec![rounded],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let tol = Document::default().resolution().approx();
    let plan =
        crate::plan::plan(&body, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(plan.corners().len(), 2);
    let rounds = [round];
    let ((named, other), _) = halts(|b, s| {
        let mut asked = Asked::new(&body, plan.corners(), &rounds, TOL, b, s)?;
        let named = asked.named(top, rounded, b, s)?;
        Ok((named, asked.other(top, rounded, b, s)?))
    });
    assert_eq!((named, other), (None, Some(fold)));
}
