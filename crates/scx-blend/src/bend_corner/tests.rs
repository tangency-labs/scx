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
