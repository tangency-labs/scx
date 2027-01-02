// Written for solidcorex. Apache-2.0.
//! The work of a rim's bends (row `PF11513`): paid for and stopped wherever it stands, whatever comes of it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::sync::Mutex;

use scx_brep::op::PlainCx;
use scx_brep::{Face, UseGeom};
use scx_curve::Curve2;
use scx_make::{Span, extrude_joined};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2 as P2;
use scx_planar::{Region, Segment};

use super::*;

/// The stops (by address) set at a payment here, and how many payments go first.
static STOPS: Mutex<BTreeMap<usize, usize>> = Mutex::new(BTreeMap::new());

/// The calls watched here (by their stop's address): the most spans each may read an edge at, in place of
/// [`MOST_SPANS`], and the edges it gathered into runs past the one each run starts at.
static WATCHED: Mutex<BTreeMap<usize, (usize, usize)>> = Mutex::new(BTreeMap::new());

pub(super) fn spans_allowed(stop: &Stop) -> Option<usize> {
    WATCHED.lock().unwrap().get(&key(stop)).map(|w| w.0)
}

pub(super) fn an_edge_is_gathered(stop: &Stop) {
    if let Some(w) = WATCHED.lock().unwrap().get_mut(&key(stop)) {
        w.1 += 1;
    }
}

/// The curves watched here (by their address), and how many speeds of each were read.
static SPEEDS: Mutex<BTreeMap<usize, usize>> = Mutex::new(BTreeMap::new());

pub(super) fn a_speed_is_read(curve: &Curve) {
    if let Curve::Nurbs(c) = curve
        && let Some(read) = SPEEDS.lock().unwrap().get_mut(&Arc::as_ptr(c).addr())
    {
        *read += 1;
    }
}

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop).addr()
}

pub(crate) fn sets_the_stop(stop: &Stop) {
    let mut at = STOPS.lock().unwrap();
    if let Some(left) = at.get_mut(&key(stop)) {
        if *left == 0 {
            stop.set();
            at.remove(&key(stop));
        } else {
            *left -= 1;
        }
    }
}

/// `f` under `limit` units, the stop set at its payment after `stop_after` others; with the units it paid.
fn under<T>(
    limit: u64,
    stop_after: Option<usize>,
    f: impl FnOnce(&mut Budget, &Stop) -> T,
) -> (T, u64) {
    let (mut budget, stop) = (Budget::new(limit), Stop::new());
    if let Some(k) = stop_after {
        STOPS.lock().unwrap().insert(key(&stop), k);
    }
    let got = f(&mut budget, &stop);
    STOPS.lock().unwrap().remove(&key(&stop));
    (got, budget.used())
}

/// That `f`, which gives `Ok` for some units, ends by the budget with any fewer and by a stop at any payment.
/// Those units.
pub(crate) fn halts<T>(f: &dyn Fn(&mut Budget, &Stop) -> Result<T, Halt>) -> u64 {
    halts_past(20, f)
}

/// [`halts`] where the stop ends it after `late` payments and more.
fn halts_past<T>(late: usize, f: &dyn Fn(&mut Budget, &Stop) -> Result<T, Halt>) -> u64 {
    let (whole, used) = under(u64::MAX, None, f);
    assert!(whole.is_ok());
    assert!(under(used, None, f).0.is_ok());
    for limit in [0, 1, used / 3, used / 2, used - 1] {
        let (got, _) = under(limit, None, f);
        assert!(matches!(got, Err(Halt::Exhausted(_))), "{limit} of {used}");
    }
    let mut first = usize::MAX;
    for after in [0, 1, 5, 20, 100, 400] {
        let (got, spent) = under(u64::MAX, Some(after), f);
        if got.is_ok() {
            // fewer payments than that
            first = first.min(after);
            continue;
        }
        assert!(matches!(got, Err(Halt::Stopped)), "{after}");
        assert!(spent <= used, "{after}: {spent} of {used}");
    }
    assert!(first > late, "no late stop: {first}");
    used
}

fn extruded(outline: Vec<Segment>, joins: &[Vec<bool>], height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
    let cx = &mut PlainCx::new();
    extrude_joined(&region, joins, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The rim at the top, `height` up, rounded `r`.
fn top(body: &Brep, height: f64, r: f64) -> Vec<BlendAsk> {
    let edges = (body.edges())
        .filter(|e| {
            let ends = [e.start(), e.end()].map(|v| v.point().z);
            ends.iter().all(|z| (z - height).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    vec![BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

/// A disc of radius about 20 in `n` splines, each smooth to the next.
fn disc(n: u32) -> Brep {
    let step = TAU / f64::from(n);
    let at = |a: f64, r: f64| P2::new(r * fmath::cos(a), r * fmath::sin(a));
    let outline = (0..n)
        .map(|k| {
            let a = step * f64::from(k);
            let b = if k + 1 == n { 0.0 } else { a + step };
            // the cubic nearest the arc: its handles along the tangents
            let (start, end, reach) = (
                at(a, 20.0),
                at(b, 20.0),
                4.0 / 3.0 * fmath::tan(0.25 * step),
            );
            Segment::Cubic {
                start,
                c1: P2::new(start.x - reach * start.y, start.y + reach * start.x),
                c2: P2::new(end.x + reach * end.y, end.y - reach * end.x),
                end,
            }
        })
        .collect();
    extruded(outline, &[], 30.0)
}

/// The lobe of the case lab, its one bend beside a sharp notch on either side and one at its middle.
fn lobe() -> Brep {
    let whole = [
        [0.0, 0.0],
        [0.0, -10.0],
        [30.0, 30.0],
        [-10.0, 0.0],
        [0.0, 0.0],
    ];
    let halves = |c: &[[f64; 2]]| {
        let mut row = c.to_vec();
        let (mut before, mut after) = (vec![row[0]], vec![row[row.len() - 1]]);
        while row.len() > 1 {
            row = (row.windows(2))
                .map(|w| [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])])
                .collect();
            before.push(row[0]);
            after.push(row[row.len() - 1]);
        }
        after.reverse();
        [before, after]
    };
    let quarters = (halves(&whole).iter().flat_map(|h| halves(h.as_slice())))
        .map(|c| {
            let at: Vec<P2> = c.iter().map(|q| P2::new(q[0], q[1])).collect();
            Segment::bezier(&at).unwrap()
        })
        .collect();
    extruded(quarters, &[vec![false, true, false, true]], 10.0)
}

/// A rim of many splines that bend nowhere so tightly: read a little and left, or, where the round is over half
/// the bend's radius, read whole. Both are paid for a piece at a time, and end where they stand.
#[test]
fn an_easy_dense_rim_is_paid_for_and_stopped() {
    for (r, least) in [(3.0, 4), (12.0, 256)] {
        let mut works = Vec::new();
        for n in [32, 64, 128] {
            let body = disc(n);
            let asks = top(&body, 30.0, r);
            assert_eq!(asks[0].edges.len(), n as usize);
            let used = halts(&|budget, stop| {
                let got = found(&body, &asks, budget, stop)?;
                assert!(got.bends.is_empty() && got.short.is_empty());
                Ok(())
            });
            assert!(used >= least * u64::from(n), "{n} at {r}: {used}");
            works.push(used);
        }
        for w in works.windows(2) {
            assert!(w[1] < 5 * w[0] / 2, "{r}: {works:?}");
        }
    }
}

/// The lengths along the end of a curvature-continuous round of 5, a weighted spline of degree 7, moved by
/// `by`; with the room for rounding its place gives, or `room`.
fn measured(
    by: [f64; 3],
    room: Option<f64>,
    limit: u64,
    after: Option<usize>,
) -> (Result<f64, Miss>, u64) {
    let points: Vec<[f64; 3]> = [
        [0.0, 0.0],
        [0.0, 1.5],
        [0.0, 3.0],
        [0.0, 4.5],
        [0.5, 5.0],
        [2.0, 5.0],
        [3.5, 5.0],
        [5.0, 5.0],
    ]
    .map(|[y, z]| [by[0], y + by[1], z + by[2]])
    .to_vec();
    let ends = [points[0], points[7]].map(|[x, y, z]| Point3::new(x, y, z));
    let weights = vec![1.0, 0.6, 0.3, 0.15, 0.15, 0.3, 0.6, 1.0];
    let knots = KnotVector::new(7, [[0.0; 8], [1.0; 8]].concat()).unwrap();
    let curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ));
    under(limit, after, |budget, stop| {
        let mut piece = whole(curve.clone());
        piece.rounding = room.unwrap_or_else(|| rounding(&curve, ends));
        piece.measure(&mut Work { budget, stop })?;
        Ok(piece.length())
    })
}

/// The whole of `curve`, over 0 to 1, as the one piece of a rim, not measured yet. Its edge and wall are any.
fn whole(curve: Curve) -> Piece {
    let body = disc(32);
    let edge = body.edges().next().unwrap().id();
    Piece {
        edge,
        wall: body.edge_face_pair(edge).unwrap()[0],
        over: Extent1d::new(0.0, 1.0).unwrap(),
        forward: true,
        from: 0.0,
        marks: vec![(0.0, 0.0)],
        unit: unit(&curve),
        rounding: rounding(&curve, [curve.point(0.0), curve.point(1.0)]),
        curve,
    }
}

/// The spans `curve` is read at, and its bends tighter than `big` toward -Y in the plane square to Z: the radius
/// of each.
fn bends_of(curve: Curve, big: f64) -> (usize, Vec<f64>) {
    let mut piece = whole(curve);
    let (got, _) = under(u64::MAX, None, |budget, stop| {
        let work = &mut Work { budget, stop };
        assert!(may_bend(&piece.curve, piece.over, big, work)?);
        piece.measure(work)?;
        let spans = piece.marks.len() - 1;
        let outline = Outline {
            total: piece.length(),
            base: piece.wall,
            pieces: vec![piece],
            closed: false,
            joints: Vec::new(),
            normal: Vec3::new(0.0, 0.0, -1.0),
            turned: false,
            down: Vec3::new(0.0, 0.0, -1.0),
        };
        let tops = outline.tops(big + TURNS * outline.total, work)?;
        Ok::<_, Miss>((spans, tops.bends.iter().map(|b| b.2).collect()))
    });
    got.unwrap()
}

/// A plain cubic 100 long with one bend 0.28 wide of radius 61.25, its middle at `mid`, `z` up.
fn short_bend(mid: f64, z: f64) -> Curve {
    let inner = (-3..=3).map(|i| (mid + 0.07 * f64::from(i)) / 100.0);
    let knots: Vec<f64> = ([0.0; 4].into_iter())
        .chain(inner)
        .chain([1.0; 4])
        .collect();
    let points = (0..11)
        .map(|j| {
            let x = 100.0 * (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0;
            [x, if j == 5 { 0.00004 } else { 0.0 }, z]
        })
        .collect();
    let knots = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// A plain rim gets no room for its points' rounding: with it the spans of this one far up were as wide as they
/// start, and its bend of 61.25 lay between two reads that showed none.
#[test]
fn a_short_bend_of_a_plain_rim_is_found_far_from_the_origin() {
    for z in [0.0, 9e6] {
        let curve = short_bend(50.371, z);
        assert_eq!(whole(curve.clone()).rounding, 0.0);
        let (spans, bends) = bends_of(curve, 80.0);
        assert_eq!(spans, 180, "{z}");
        assert_eq!(bends.len(), 1, "{z}: {bends:?}");
        assert!((bends[0] - 61.25).abs() < 0.01, "{z}: {bends:?}");
    }
}

/// With its middle a little further on the reads show no bend under 65, near the origin and far from it alike.
#[test]
fn a_bend_the_reads_step_over_is_stepped_over_far_from_the_origin_too() {
    for z in [0.0, 9e6] {
        assert_eq!(
            bends_of(short_bend(50.390_625, z), 65.0),
            (156, Vec::new()),
            "{z}"
        );
    }
}

/// A straight weighted cubic 0.0015 long: as many spans far from the origin as near it. Its curvature is read off
/// its jets, whose rounding shows bends there that it has not; near the origin it shows none.
#[test]
fn a_straight_weighted_rim_has_the_spans_it_has_near_the_origin() {
    let read = |y: f64| {
        let points = (0..4).map(|j| [0.0005 * f64::from(j), y, 0.0]).collect();
        let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let weights = Some(vec![1.0, 0.6, 0.15, 1.0]);
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()));
        bends_of(curve, 80.0)
    };
    assert_eq!(read(0.0), (SPANS, Vec::new()));
    assert_eq!(read(9e6).0, SPANS);
}

/// The places away from the origin where the halving did not settle (issue 3868).
const FAR: [[f64; 3]; 3] = [[0.0, -1000.0, 0.0], [-1e4; 3], [1e5; 3]];

/// A rim's length is read to the rounding of its points: far from the origin it costs what it does near it,
/// where its spans were halved up to 24 times over, and it is the same length.
#[test]
fn a_rim_far_from_the_origin_is_read_for_as_little() {
    let (near, used) = measured([0.0; 3], None, u64::MAX, None);
    let near = near.unwrap();
    for by in FAR {
        let (far, spent) = measured(by, None, 2 * used, None);
        let far = far.unwrap_or_else(|e| panic!("{by:?}: {e:?} for {spent}, {used} near"));
        assert!((far - near).abs() < 1e-8, "{by:?}: {far}, near {near}");
    }
}

/// The halving itself asks the budget and the stop: with no room for rounding it goes on far from the origin as
/// it did, and ends at the units it has, and at a stop set in the middle of it.
#[test]
fn a_halving_that_does_not_settle_ends_by_the_budget_and_the_stop() {
    for by in FAR {
        let (got, used) = measured(by, Some(0.0), 4000, None);
        assert!(
            matches!(got, Err(Miss::Halted(Halt::Exhausted(_)))),
            "{by:?}: {got:?} for {used}"
        );
        // each payment is the 4 units of a place on a spline of degree 7
        let (got, used) = measured(by, Some(0.0), u64::MAX, Some(700));
        assert!(
            matches!(got, Err(Miss::Halted(Halt::Stopped))),
            "{by:?}: {got:?} for {used}"
        );
        assert_eq!(used, 4 * 701, "{by:?}");
    }
}

/// A halving that does not settle ends by itself too, with no budget to end it, and the rim is not read.
#[test]
fn a_halving_that_does_not_settle_ends_without_a_budget() {
    for by in FAR {
        let (got, used) = measured(by, Some(0.0), u64::MAX, None);
        assert_eq!(got, Err(Miss::Unread), "{by:?}");
        assert!(used <= 4 * 2 * (MOST_SPANS as u64 + 100), "{by:?}: {used}");
    }
}

/// Nothing of a rim is read before it is paid for and the stop asked, its first span too.
#[test]
fn no_speed_is_read_before_it_is_paid_for() {
    let curve = short_bend(50.371, 0.0);
    let Curve::Nurbs(c) = &curve else {
        panic!("a spline");
    };
    let at = Arc::as_ptr(c).addr();
    SPEEDS.lock().unwrap().insert(at, 0);
    let read = |limit, after| {
        let (got, _) = under(limit, after, |budget, stop| {
            whole(curve.clone()).measure(&mut Work { budget, stop })
        });
        (got, SPEEDS.lock().unwrap()[&at])
    };
    for (limit, after) in [(0, None), (u64::MAX, Some(0))] {
        let (got, speeds) = read(limit, after);
        assert!(matches!(got, Err(Miss::Halted(_))), "{got:?}");
        assert_eq!(speeds, 0);
    }
    // the first span's three lengths, of five places each
    let (got, speeds) = read(1, None);
    assert!(matches!(got, Err(Miss::Halted(_))), "{got:?}");
    assert_eq!(speeds, 15);
    SPEEDS.lock().unwrap().remove(&at);
}

/// A closed rim with an edge whose length does not settle is gathered once, not once from each of its edges, and
/// gives neither a bend nor a size. The same paid for and stopped.
#[test]
fn a_rim_that_is_not_read_is_gathered_once() {
    let mut units = Vec::new();
    for n in [32, 64, 128] {
        let body = disc(n);
        let asks = top(&body, 30.0, 12.0);
        units.push(halts(&|budget, stop| {
            WATCHED.lock().unwrap().insert(key(stop), (10, 0));
            let got = found(&body, &asks, budget, stop);
            let (_, gathered) = WATCHED.lock().unwrap().remove(&key(stop)).unwrap();
            let got = got?;
            assert!(got.bends.is_empty() && got.short.is_empty());
            assert_eq!(gathered, n as usize - 1);
            Ok(())
        }));
    }
    assert!(units[2] < 5 * units[0], "{units:?}");
}

/// The search of the largest size for a refusal, on one that has none, ends by the caller's budget and stop as by
/// its own.
#[test]
fn a_failed_search_of_a_size_is_paid_for_and_stopped() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.5);
    let got = found(&body, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let [short] = got.short.as_slice() else {
        panic!("{got:?}")
    };
    assert!(got.bends.is_empty());
    let used = halts(&|budget, stop| {
        let (below, limit) = short.below(&body, budget, stop)?.unwrap();
        assert!((below - 1.3833).abs() < 1e-4, "{below}");
        assert_eq!(limit, BendLimit::Room);
        Ok(())
    });
    assert!(used > 1000, "{used}");
}

/// The bends, the cuts and each face beside a bend, of one fit or on a wall in two pieces.
#[test]
fn a_bend_s_corner_is_paid_for_and_stopped() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.2);
    let proofs = Proofs::Sample;
    let doc = Document::default();
    halts(&|budget, stop| {
        let cut = cut(&body, &asks, proofs, doc, budget, stop)?.unwrap();
        assert!(cut.unsettled.is_none());
        Ok(())
    });
    let mut whole = Budget::unlimited();
    let stop = Stop::new();
    let cut = cut(&body, &asks, proofs, doc, &mut whole, &stop).unwrap();
    let cut = cut.unwrap();
    let bends = bends(&cut.body, &cut.asks, proofs, &mut whole, &stop).unwrap();
    assert_eq!(bends.bends.len(), 3);
    let mut pieces = Vec::new();
    for b in bends.bends {
        let near = 0.01 * body.resolution().approx().mm();
        for i in 0..2 {
            let used = halts(&|budget, stop| {
                let side = settled(b.side(i, near, &mut Work { budget, stop }))?;
                assert!(side.is_some());
                Ok(())
            });
            assert!(used > 1000, "{used}");
        }
        let tol = cut.body.resolution().approx().mm();
        let made = b.bridge(&cut.body, tol, &mut whole, &stop).unwrap();
        pieces.push(made.unwrap().edges.len());
    }
    // the far bend's rim is in two
    assert!(pieces.contains(&2), "{pieces:?}");
}

/// The contacts are looked for once more on the cut rim: a rim that was not cut there is told by its first contact.
#[test]
fn a_contact_not_at_its_cut_is_told() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.2);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let work = &mut Work {
        budget: &mut budget,
        stop: &stop,
    };
    let got = bends(&body, &asks, Proofs::Sample, work.budget, work.stop).unwrap();
    assert_eq!(uncut(&body, &got.bends, work).unwrap().len(), 6);
    let doc = Document::default();
    let cut = cut_at(&body, &asks, &got.bends, doc, work).unwrap();
    // read on the cut rim, a round a little larger has its contacts past the cuts
    let larger = top(&cut.body, 10.0, 1.21);
    let again = bends(&cut.body, &larger, Proofs::Sample, work.budget, work.stop).unwrap();
    let left = uncut(&cut.body, &again.bends, work).unwrap();
    assert_eq!(left.len(), 6);
    assert!((left[0].big - 1.21).abs() < 1e-12);
}

/// The flat face `height` up.
fn cap(body: &Brep, height: f64) -> FaceId {
    let flat = |f: &Face<'_>| {
        (f.outward_flat())
            .is_some_and(|(p, n)| (n - Vec3::Z).length() < 1e-9 && (p.z - height).abs() < 1e-9)
    };
    body.faces().find(flat).unwrap().id()
}

/// Knots for `n` spans of degree 1, evenly over `a..b`.
fn even(n: usize, [a, b]: [f64; 2]) -> KnotVector {
    let at = |k: usize| a + (b - a) * k as f64 / n as f64;
    let inner = (0..=n).map(at);
    KnotVector::new(1, [a].into_iter().chain(inner).chain([b]).collect()).unwrap()
}

/// `body` with its cap `height` up on a net of `n + 1` by `n + 1` points in its plane, but the last of them
/// `off` it.
fn on_a_net(body: &Brep, height: f64, n: usize, off: f64) -> Brep {
    let id = cap(body, height);
    let plane = body.face(id).unwrap().surface().clone();
    let at = |k: usize| -40.0 + 80.0 * k as f64 / n as f64;
    let mut points: Vec<[f64; 3]> = (0..=n)
        .flat_map(|i| (0..=n).map(move |j| (i, j)))
        .map(|(i, j)| {
            let p = plane.point(Point2::new(at(i), at(j)));
            [p.x, p.y, p.z]
        })
        .collect();
    points.last_mut().unwrap()[2] += off;
    let knots = || even(n, [-40.0, 40.0]);
    let net = Net::new(n + 1, n + 1, points).unwrap();
    let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = net.into();
    draft.finish(&Document::default()).unwrap().0
}

/// A cap on a net is read a block of its points at a time, flat or not: one that leaves the plane at its last
/// point alone is read whole. The search over a rim of it ends there too, before the wall is looked at.
#[test]
fn a_cap_s_net_is_paid_for_and_stopped() {
    let plain = disc(8);
    for off in [0.0, 1.0] {
        for n in [100, 200] {
            let body = on_a_net(&plain, 30.0, n, off);
            let face = (top(&body, 30.0, 12.0)[0].edges.iter())
                .find_map(|&e| {
                    let pair = body.edge_face_pair(e)?;
                    (pair.into_iter()).find(|&f| {
                        matches!(body.face(f).unwrap().surface(), Surface::Nurbs(s) if s.points().rows().len() > n)
                    })
                })
                .unwrap();
            let used = halts(&|budget, stop| {
                let got = flat(&body, face, &mut Work { budget, stop })?;
                assert_eq!(got.is_some(), off == 0.0);
                Ok(())
            });
            let points = (n as u64 + 1).pow(2);
            assert!((points..points + 1000).contains(&used), "{n}: {used}");
            let asks = top(&body, 30.0, 12.0);
            let whole = halts(&|budget, stop| {
                let got = found(&body, &asks, budget, stop)?;
                assert!(got.bends.is_empty());
                Ok(())
            });
            assert!(whole > points, "{n}: {whole}");
        }
    }
}

/// Which side of a cap's outline a point is on costs what the outline comes to, on it, in a hole and beside it: a
/// cap of many holes, and one of a single long trim.
#[test]
fn a_side_of_a_cap_is_paid_for_and_stopped() {
    let square = |x: f64, y: f64, w: f64| -> Vec<Segment> {
        let at = [(x, y), (x + w, y), (x + w, y + w), (x, y + w)].map(|(x, y)| P2::new(x, y));
        (0..4)
            .map(|k| Segment::line(at[k], at[(k + 1) % 4]))
            .collect()
    };
    let plate = |n: usize| {
        let holes = (0..n * n)
            .map(|k| {
                let (x, y) = ((k / n) as f64, (k % n) as f64);
                let mut hole = square(1.0 + 2.0 * x, 1.0 + 2.0 * y, 1.0);
                hole.reverse();
                hole.iter()
                    .map(|s| Segment::line(s.end(), s.start()))
                    .collect()
            })
            .collect();
        let doc = Document::default();
        let outline = square(0.0, 0.0, 2.0 * n as f64 + 1.0);
        let region = Region::new(outline, holes, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let cx = &mut PlainCx::new();
        scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
            .unwrap()
            .body
    };
    // one side of the square as a line in `n` spans
    let trimmed = |n: usize| {
        let body = extruded(square(0.0, 0.0, 9.0), &[], 5.0);
        let mut draft = body.edit();
        let face = draft.face_mut(cap(&body, 5.0)).unwrap();
        let UseGeom::Pcurve { curve, interval } = &mut face.loops[0].uses[0].geom else {
            panic!("a pcurve")
        };
        let ends = [interval.min(), interval.max()];
        let points = (0..=n)
            .map(|k| {
                let p = curve.point(ends[0] + (ends[1] - ends[0]) * k as f64 / n as f64);
                [p.x, p.y]
            })
            .collect();
        let spline = NurbsCurve::new(even(n, ends), points, None).unwrap();
        *curve = Curve2::Nurbs(Arc::new(spline));
        draft.finish(&Document::default()).unwrap().0
    };
    let tol = Document::default().resolution().approx().mm();
    let cases = [
        // each loop is paid for by the look as by the reading
        (plate(8), 64, 20, [[0.5, 0.5], [1.5, 1.5], [-3.0, 0.5]]),
        (plate(16), 256, 20, [[0.5, 0.5], [1.5, 1.5], [-3.0, 0.5]]),
        (
            trimmed(20_000),
            1250,
            0,
            [[4.0, 4.0], [-3.0, 4.0], [4.0, -3.0]],
        ),
    ];
    for (body, least, late, places) in cases {
        let face = cap(&body, 5.0);
        for (k, [x, y]) in places.into_iter().enumerate() {
            let on = |strict: bool, late: usize| {
                halts_past(late, &|budget, stop| {
                    let p = Point3::new(x, y, 5.0);
                    let got =
                        crate::tight::on_face_within(&body, face, p, tol, strict, budget, stop)?;
                    assert_eq!(got, Some(k == 0), "{x} {y}");
                    Ok(())
                })
            };
            // a point off the outline's box is told by that alone
            let late = if k == 0 { late } else { 0 };
            let used = on(true, late);
            assert!(used > least, "{x} {y}: {used}");
            if k > 0 {
                // the edges are asked too
                let again = on(false, late);
                assert!(again > 3 * used / 2, "{x} {y}: {again} after {used}");
            }
        }
    }
}

/// A place a rounding beside a wall's side is outside at once by its own foot, and hundreds of units are spent on it
/// by the foot placed in the wall's box: the second look is paid for by itself, and twice the first look's price ends
/// inside it.
#[test]
fn the_second_look_at_a_side_is_paid_for_by_itself() {
    let doc = Document::default();
    let tol = doc.resolution().approx().mm();
    let mut seen = 0;
    for u0 in [0.5, 0.125, 1.0, 1.25] {
        let (draft, face) = scx_testkit::bodies::uv_window(u0).unwrap();
        let (body, _) = draft.finish(&doc).unwrap();
        for k in 0..400 {
            let at = Point2::new(u0 - f64::from(k) * 1e-17, 0.371);
            let p = body.face(face).unwrap().surface().point(at);
            let look = |strict: bool, budget: &mut Budget, stop: &Stop| {
                crate::tight::on_face_within(&body, face, p, tol, strict, budget, stop)
            };
            let (got, first) = under(u64::MAX, None, |b, s| look(true, b, s));
            let (_, used) = under(u64::MAX, None, |b, s| look(false, b, s));
            // outside by the first look, at a small price, and the second is another
            if got != Ok(Some(false)) || first > 100 || used < 2 * first + 200 {
                continue;
            }
            seen += 1;
            assert_eq!(halts_past(0, &|b, s| look(false, b, s)), used);
            for limit in [2 * first, 2 * first + 50] {
                let (got, _) = under(limit, None, |b, s| look(false, b, s));
                assert!(matches!(got, Err(Halt::Exhausted(_))), "{limit} of {used}");
            }
            break;
        }
    }
    assert!(seen > 0, "no such place");
}

/// Many contacts on one cap: each split goes over the whole outline, with what the splits before it added, and
/// that is what is paid.
#[test]
fn many_cuts_of_one_cap_are_paid_for_by_the_uses_gone_over() {
    let n = 64;
    let body = disc(n);
    let edges = top(&body, 30.0, 12.0).remove(0).edges;
    let at: Vec<Uncut> = (edges.iter())
        .map(|&edge| {
            let Some(EdgeShape::Curve { interval, .. }) =
                body.edge(edge).map(scx_brep::Edge::shape)
            else {
                panic!("a curve")
            };
            Uncut {
                edge,
                wall: body.edge_face_pair(edge).unwrap()[0],
                big: 12.0,
                at: interval.mid(),
            }
        })
        .collect();
    // the uses on the faces beside the edge of split `k`, counted on the body as the splits before it left it
    let mut visits = 0;
    for (k, next) in at.iter().enumerate() {
        let mut draft = body.edit();
        let work = &mut Work {
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        split(&body, &mut draft, &at[..k], work).unwrap();
        let (now, _) = draft.finish(&Document::default()).unwrap();
        let pair = now.edge_face_pair(next.edge).unwrap();
        visits += (pair.iter())
            .map(|&f| now.face(f).unwrap().uses().count() as u64)
            .sum::<u64>();
    }
    let n = u64::from(n);
    assert!(visits > n * n, "{visits}");
    let used = halts_past(100, &|budget, stop| {
        let made = settled(split(
            &body,
            &mut body.edit(),
            &at,
            &mut Work { budget, stop },
        ))?;
        assert_eq!(made.unwrap().len() as u64, n);
        Ok(())
    });
    // and one for each cut, each side of its edge, and each outline first met
    assert_eq!(used, visits + n + 2 * n + n + 1);
}

/// Many asks of one edge each: the search over them is paid for in blocks across the asks, whatever they ask for,
/// and stopped at each.
#[test]
fn many_asks_of_one_edge_are_paid_for_and_stopped() {
    let body = lobe();
    let line = (body.edges())
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    for (section, each) in [(Section::Circle, 2_usize), (Section::Chord, 1)] {
        let asks = |n: usize| {
            let ask = BlendAsk {
                edges: vec![line],
                size: Size::Radius(Length::from_mm(1.0)),
                section,
            };
            vec![ask; n]
        };
        let run = |n: usize, stop: &Stop| {
            let mut budget = Budget::unlimited();
            let got = found(&body, &asks(n), &mut budget, stop).map(|f| f.bends.len());
            (got, budget.used())
        };
        let stop = Stop::new();
        for n in [0, 1, 32, 33, 64, 65, 1000] {
            let units = (n * each).div_ceil(64) as u64;
            assert_eq!(run(n, &stop), (Ok(0), units), "{n}");
        }
        let many = asks(1000);
        halts_past(5, &|budget, stop| {
            found(&body, &many, budget, stop).map(|_| ())
        });
        stop.set();
        assert_eq!(run(1, &stop).0, Err(Halt::Stopped));
    }
}
