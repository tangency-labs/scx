// Written for solidcorex. Apache-2.0.
//! What the look for an unpicked piece past a run-on's end reads and pays for (row `PF12205`).

#![allow(clippy::panic, clippy::indexing_slicing)]

use scx_brep::Split;

use super::*;

/// The poles of the long spline.
const POLES: usize = 500;
/// The cuts of a far edge of the block, whose pieces are misses.
const MISSES: usize = 40;

/// What the steps before did to the edges.
type Before<'a> = Option<&'a EntityChanges<EdgeId>>;

/// The edge of `body` from `(a, 0, 0)` to `(b, 0, 0)`.
fn along(body: &Brep, a: f64, b: f64) -> EdgeId {
    let is = |x: f64, p: Point3| (p - Point3::new(x, 0.0, 0.0)).length() < 1e-9;
    let spans = |e: &scx_brep::Edge<'_>| {
        let (p, q) = (e.start().point(), e.end().point());
        (is(a, p) && is(b, q)) || (is(b, p) && is(a, q))
    };
    body.edges().find(spans).unwrap().id()
}

/// `body` with `edge` cut at each `x` of `xs`.
fn cut_at(body: &Brep, edge: EdgeId, xs: &[f64]) -> Brep {
    let e = body.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("no curve")
    };
    let (lo, hi) = (curve.point(interval.min()).x, curve.point(interval.max()).x);
    let mut ts: Vec<f64> = (xs.iter())
        .map(|x| interval.min() + interval.length() * (x - lo) / (hi - lo))
        .collect();
    ts.sort_by(f64::total_cmp);
    let mut draft = body.edit();
    draft.split_edge_at(edge, &ts).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// `body` with the straight `edge` held as a spline of [`POLES`] poles on its line.
fn as_spline(body: &Brep, edge: EdgeId) -> Brep {
    let mut draft = body.edit();
    let geom = draft.edge_mut(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = &geom.shape else {
        panic!("no curve")
    };
    let last = (POLES - 1) as f64;
    let ts: Vec<f64> = (0..POLES)
        .map(|k| interval.min() + interval.length() * k as f64 / last)
        .collect();
    let points = ts.iter().map(|&t| curve.point(t));
    let points = points.map(|p| [p.x, p.y, p.z]).collect();
    let mut knots = vec![ts[0]];
    knots.extend(&ts);
    knots.push(ts[POLES - 1]);
    let knots = KnotVector::new(1, knots).unwrap();
    geom.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into()),
        interval: *interval,
    };
    draft.finish(&Document::default()).unwrap().0
}

/// A block 15 long, its edge on the x axis in three pieces, 0 to 5, 5 to 10 and 10 to 15: the last is a
/// spline of 500 poles, and another edge is in 41 pieces. The first is picked and ends at 5. Each
/// slot, each pole, each entry of the earlier steps' changes and each piece is paid for before it is read,
/// the changes once for two such edges, a picked spline's poles not at all, and a stop at any of them ends
/// the look there.
#[test]
fn an_unpicked_piece_past_the_end_is_paid_for_as_it_is_read() {
    let doc = Document::default();
    let mut own = scx_brep::op::PlainCx::new();
    let block = scx_make::block(
        &Frame::WORLD,
        [15.0, 12.0, 10.0].map(Length::from_mm),
        &mut own.cx(&doc),
    )
    .unwrap()
    .body;
    let long = |e: &scx_brep::Edge<'_>| {
        let (p, q) = (e.start().point(), e.end().point());
        p.y > 11.0 && (p.x - q.x).abs() > 14.0
    };
    let far = block.edges().find(long).unwrap().id();
    let steps = (MISSES + 1) as f64;
    let misses: Vec<f64> = (1..=MISSES).map(|k| 15.0 * k as f64 / steps).collect();
    let body = cut_at(&block, far, &misses);
    let body = cut_at(&body, along(&body, 0.0, 15.0), &[5.0, 10.0]);
    let (first, middle) = (along(&body, 0.0, 5.0), along(&body, 5.0, 10.0));
    let piece = along(&body, 10.0, 15.0);
    let body = as_spline(&body, piece);
    let slots = body.edge_slots();
    assert_eq!(slots, 12 + MISSES + 2);

    let wall = body.faces().next().unwrap().id();
    let ends = [(Point3::new(5.0, 0.0, 0.0), Vec3::X, wall)];
    let look = |body: &Brep, step: (&Brep, Before<'_>, &Brep), picks: &[EdgeId], grant: usize| {
        let mut asked = 0;
        let picked = picks.iter().copied().collect();
        let found = unpicked_past(body, step, &picked, &ends, 1e-5, || {
            asked += 1;
            if asked > grant {
                return Err(InsertError::Stopped);
            }
            Ok(())
        });
        (found, asked)
    };
    let ends_at = |body: &Brep, step: (&Brep, Before<'_>, &Brep), picks: &[EdgeId]| {
        let (found, all) = look(body, step, picks, usize::MAX);
        for grant in 0..all {
            let short = look(body, step, picks, grant);
            assert_eq!(short, (Err(InsertError::Stopped), grant + 1));
        }
        (found.unwrap(), all)
    };

    // left as it was: a slot each, and the one spline's ends and poles
    let same = (&body, None, &body);
    assert_eq!(ends_at(&body, same, &[first]), (None, slots + 1 + POLES));
    // a pick is passed over before its curve is read
    assert_eq!(ends_at(&body, same, &[first, piece]), (None, slots));
    // cut by the step: named, and what lies past it in the body is not read
    let after = cut_at(&body, piece, &[12.0]);
    let named = ends_at(&body, (&body, None, &after), &[first]);
    assert_eq!(named, (Some((piece, wall)), piece.index() + 2 + POLES));

    // an earlier step cut the far piece in two and left the middle one: both are past an end at 4, and
    // the changes, many of them of edges elsewhere, are read once for the two
    let ends_4 = [(Point3::new(4.0, 0.0, 0.0), Vec3::X, wall)];
    let at = cut_at(&body, piece, &[12.0]);
    let halves = vec![along(&at, 10.0, 12.0), along(&at, 12.0, 15.0)];
    let mut before = EntityChanges::<EdgeId>::default();
    before.removed = (0..200).map(|k| EdgeId::from_raw(10_000 + k)).collect();
    before.split = vec![Split {
        from: piece,
        pieces: halves.clone(),
    }];
    let paid = |after: &Brep| {
        let mut asked = 0;
        let picked = BTreeSet::from([first]);
        let step = (&at, Some(&before), after);
        let found = unpicked_past(&body, step, &picked, &ends_4, 1e-5, || {
            asked += 1;
            Ok(())
        });
        (found.unwrap(), asked)
    };
    // 200 gone, the split and its two pieces; then the middle piece and the two halves
    assert_eq!(paid(&at), (None, slots + 1 + POLES + 203 + 3));
    let after = cut_at(&at, halves[1], &[13.0]);
    assert_eq!(paid(&after).0, Some((piece, wall)));
    let after = cut_at(&at, middle, &[7.0]);
    assert_eq!(paid(&after).0, Some((middle, wall)));

    // the cuts joined again leave their slots empty, and those are paid for too
    let mut draft = body.edit();
    for v in body.vertices().filter(|v| {
        let p = v.point();
        p.y > 11.0 && p.x > 1e-9 && p.x < 15.0 - 1e-9
    }) {
        draft.join_edges_at(v.id(), &BTreeSet::new(), &doc).unwrap();
    }
    let joined = draft.finish(&doc).unwrap().0;
    assert_eq!(
        (joined.edges().len(), joined.edge_slots()),
        (slots - MISSES, slots)
    );
    let same = (&joined, None, &joined);
    let read = ends_at(&joined, same, &[first]);
    assert_eq!(read, (None, slots + 1 + POLES));
}
