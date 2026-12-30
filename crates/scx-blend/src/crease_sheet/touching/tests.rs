// Written for solidcorex. Apache-2.0.
//! The work of [`rims_trim`](super::rims_trim)'s splits and its stitch, on its caller's budget.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use super::*;
use crate::touching_rims::tests::paid_and_polled;
use crate::{BlendOptions, Size};

/// `f` with geometry promotion off, and what it noted in a scratch of its own.
fn noted<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    assert_eq!(scratch.unreported(), 0, "nothing failed");
    (made, scratch.charged())
}

/// A ball of radius `10 sqrt 2` cut off at `y = 10` and at `z = 10`, every face a net: its two rims
/// touch at `(0, 10, 10)`. With them, asked at 1, and the touch.
fn two_rims() -> (Brep, Vec<Rim>, [Touch; 1]) {
    let at = |x, y, z| Point3::new(x, y, z);
    let mm = Length::from_mm;
    let (smooth, _) = noted(|cx| {
        let corner = Frame::new(at(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [40.0, 30.0, 30.0].map(mm), cx).unwrap();
        let ball = scx_make::sphere(&Frame::WORLD, mm(200.0_f64.sqrt()), cx).unwrap();
        let both = boolean(&block.body, &ball.body, BooleanOp::Intersect, cx);
        both.unwrap().body
    });
    let rims: Vec<Rim> = smooth
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| Rim {
            arcs: (f.uses())
                .map(|u| Arc1 {
                    edge: u.edge().id(),
                    ask: 0,
                    forward: u.record().sense == Sense::Forward,
                })
                .collect(),
        })
        .collect();
    assert_eq!(rims.len(), 2);
    let middle = |r: &Rim| match smooth.edge(r.arcs[0].edge).unwrap().shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => c.frame().origin(),
        other => panic!("{other:?}"),
    };
    let normal = middle(&rims[0]) - middle(&rims[1]);
    let plane = Cut {
        at: at(0.0, 10.0, 10.0),
        normal: normal.normalized().unwrap().into(),
    };
    let body = scx_bodyq::nurbs_twin(&smooth, &[]).unwrap().body;
    let touch = Touch {
        rims: [0, 1],
        plane,
    };
    (body, rims, [touch])
}

/// `alone` was noted once, and `budget` has it once with the readings `beside` it, to the unit.
fn once(alone: u64, beside: u64, charged: u64, budget: &Budget, what: &str) {
    assert_eq!(charged, alone, "{what}");
    assert_eq!(budget.used(), alone + beside, "{what}: {beside} beside");
}

/// The splits and the stitch are charged to the budget once and noted in the scratch once, each by
/// what the same split or stitch asked by itself reports. What is read beside them is on the budget once
/// too: the proof of the sides, by what it costs alone, and a unit for each thing looked up.
#[test]
fn the_splits_and_the_stitch_are_paid_once() {
    let (body, rims, touches) = two_rims();
    let asks = [BlendAsk {
        edges: rims.iter().flat_map(|r| &r.arcs).map(|a| a.edge).collect(),
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions::default();
    let mut rings = Vec::new();
    for (k, rim) in rims.iter().enumerate() {
        let (sheet, _) = noted(|cx| {
            let reads = opts.reads(cx.settings.proofs);
            ring(&body, &asks, rim, reads, &mut Budget::unlimited(), cx)
        });
        let sheet = sheet.unwrap().unwrap();
        let faces: Vec<FaceId> = sheet.faces.iter().map(SheetFace::face).collect();
        let mut plane = touches[0].plane;
        if k == 1 {
            plane.normal = -plane.normal;
        }
        let tool = section_plane(plane).unwrap();
        let (split, _) = noted(|cx| {
            let tools = [Tool::Surface(&tool)];
            split_faces(&sheet.body, &faces, &tools, cx).unwrap()
        });
        let (done, changes, alone) = (&split.body, &split.changes, split.report.work);
        let cuts = [(0, plane)];
        assert!(alone > 0);
        let res = Document::default().resolution();
        let near = [res.zone().mm(), res.approx().mm()];
        let mut sides = Budget::unlimited();
        let gone = past_a_cut(done, &cuts, near, &mut sides, &Stop::new());
        assert!(!gone.unwrap().unwrap().is_empty());
        let pieces = |f: &FaceId| changes.faces.split_of(*f).map_or(1, |s| s.pieces.len());
        let made = changes.edges.created.iter();
        let beside = sides.used()
            + 1
            + faces.iter().map(|f| 1 + pieces(f) as u64).sum::<u64>()
            + whole(done)
            + made
                .map(|(_, os)| 1 + os.as_slice().len() as u64)
                .sum::<u64>();
        let mut budget = Budget::unlimited();
        let (ring, charged) = noted(|cx| cut_back(sheet, &cuts, &mut budget, cx));
        once(
            alone,
            beside,
            charged,
            &budget,
            &format!("the split of rim {k}"),
        );
        rings.push(ring.unwrap().unwrap());
    }
    let (seams, _) = noted(|cx| met(&mut rings, 0, [0, 1], &mut Budget::unlimited(), cx));
    let seams = seams.unwrap().unwrap();
    let (alone, _) = noted(|cx| {
        let parts: Vec<&Brep> = rings.iter().map(|r| &r.sheet.body).collect();
        let gap = cx.doc.resolution().approx();
        let sewn = stitch_along(&parts, &seams, gap, Want::Sheets, cx).unwrap();
        let made = sewn.done.changes.faces.created.iter();
        let read: usize = made.map(|(_, os)| os.as_slice().len()).sum();
        (sewn.done.report.work, read as u64)
    });
    let (alone, read) = alone;
    assert!(alone > 0);
    let faces: usize = rings.iter().map(|r| r.sheet.faces.len()).sum();
    let mut budget = Budget::unlimited();
    let (sheet, charged) = noted(|cx| joined(rings, &seams, &mut budget, cx));
    assert!(sheet.unwrap().is_some());
    once(alone, read + faces as u64, charged, &budget, "the stitch");
}

/// The first of [`two_rims`]' rounds on nets, uncut.
fn a_ring() -> (CreaseSheet, Point3) {
    let (body, rims, _) = two_rims();
    let asks = [BlendAsk {
        edges: rims.iter().flat_map(|r| &r.arcs).map(|a| a.edge).collect(),
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions::default();
    let rim = (rims.iter())
        .find(|r| {
            let shape = body.edge(r.arcs[0].edge).unwrap().shape().clone();
            matches!(shape, EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if c.frame().origin().z > 9.0)
        })
        .unwrap();
    let (sheet, _) = noted(|cx| {
        let reads = opts.reads(cx.settings.proofs);
        ring(&body, &asks, rim, reads, &mut Budget::unlimited(), cx)
    });
    (sheet.unwrap().unwrap(), Point3::new(0.0, 0.0, 10.0))
}

/// The plane whose normal leans by `lean` from the rim's own plane's (z), towards `turn` round z, at
/// `short` below the highest place of [`a_ring`]'s round along it: its normal points down, to the round.
///
/// The round is the part of a tube of radius 1, about the circle of radius `m` at `z = 9`, from its top to
/// where it touches the ball at `ball`; the highest place is inside it for a `lean` up to that.
fn over_the_ring(lean: f64, turn: f64, short: f64) -> Cut {
    let far = 200.0_f64.sqrt() - 1.0;
    let m = (far * far - 81.0).sqrt();
    let ball = fmath::asin(m / far);
    let on = lean.min(ball);
    let out = |r: f64, z: f64| Point3::new(r * fmath::cos(turn), r * fmath::sin(turn), z);
    let n = out(fmath::sin(lean), fmath::cos(lean)) - Point3::new(0.0, 0.0, 0.0);
    let top = out(m + fmath::sin(on), 9.0 + fmath::cos(on));
    Cut {
        at: top + n * -short,
        normal: n * -1.0,
    }
}

/// How far the faces of `body` reach past `cut`, read at many points of them and of their edges.
fn past(body: &Brep, cut: Cut) -> f64 {
    let n = cut.normal.normalized().unwrap();
    let mut far = f64::NEG_INFINITY;
    let mut at = |p: Point3| far = far.max(-(p - cut.at).dot(n.into()));
    for f in body.faces() {
        for uv in f.record().line_uvs() {
            at(f.surface().point(uv));
        }
        for u in f.uses() {
            if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
                (0..=4_000_i32)
                    .for_each(|k| at(curve.point(interval.evaluate(f64::from(k) / 4_000.0))));
            }
        }
    }
    far
}

/// Leans from the rim's plane at which the highest place of the round is inside it, and one past where it
/// ends on the ball, so the place is on its edge: a plane a little lower crosses the inside in one closed
/// line there, and here the edge twice, a thin piece between.
const LEANS: [f64; 2] = [0.4, 1.2];

/// A plane that only touches a face leaves it whole on its side. One a little lower has a thin piece of
/// the face past it, and the face is not told to be on one side, however thin the piece above the
/// tolerance.
#[test]
fn a_face_with_a_thin_piece_past_a_plane_is_on_neither_side() {
    let (sheet, _) = a_ring();
    let tol = 1e-5;
    let side = |cut: Cut| {
        let n = cut.normal.normalized().unwrap();
        (sheet.body.faces()).all(|f| {
            let mut budget = Budget::unlimited();
            let told = one_side(f, (cut.at, n), tol, &mut budget, &Stop::new()).unwrap();
            assert!(budget.used() < 20_000, "{}", budget.used());
            told
        })
    };
    for lean in LEANS {
        for turn in [0.3, 2.0] {
            let what = format!("{lean} {turn}");
            assert!(side(over_the_ring(lean, turn, 0.0)), "{what}: a touch");
            assert!(side(over_the_ring(lean, turn, -1.0)), "{what}: clear");
            for thin in [3e-5, 1e-4, 1e-3, 1e-1] {
                assert!(!side(over_the_ring(lean, turn, thin)), "{what}: {thin}");
            }
        }
    }
}

/// A plane that touches the round on one side, or leaves a thin piece of it past two crossings, beside a
/// plane that cuts it: what is kept is on its side of both, or no ring is made. The cut alone is made, and
/// with the touch beside it too.
#[test]
fn a_thin_piece_beside_a_cut_is_cut_off_or_nothing_is_made() {
    let (sheet, _) = a_ring();
    let deep = Cut {
        at: Point3::new(0.0, 7.0, 0.0),
        normal: Vec3::new(0.0, -1.0, 0.0),
    };
    let cut = |cuts: &[(usize, Cut)]| {
        let sheet = sheet.clone();
        noted(|cx| cut_back(sheet, cuts, &mut Budget::unlimited(), cx))
            .0
            .unwrap()
    };
    assert!(cut(&[(0, deep)]).is_some());
    for lean in LEANS {
        // beside the cut, which crosses the round at about 0.8 and 2.35 round z
        for turn in [0.3, 0.75] {
            for thin in [0.0, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3, 1e-2] {
                let by = over_the_ring(lean, turn, thin);
                let Some(ring) = cut(&[(0, deep), (1, by)]) else {
                    assert!(thin > 0.0, "{lean} {turn}: the touch");
                    continue;
                };
                for c in [deep, by] {
                    let past = past(&ring.sheet.body, c);
                    assert!(past <= 1.1e-5, "{lean} {turn} {thin}: {past}");
                }
            }
        }
    }
}

/// The partner of a line is looked for among all pieces left, the last of them the nearest: a step a piece,
/// twice as many at twice the cost.
#[test]
fn the_partner_of_a_line_is_paid_for_piece_by_piece() {
    let (sheet, _) = a_ring();
    let body = &sheet.body;
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let line = Drawn::of(body, edges[0]).unwrap();
    for n in [2_000, 4_000] {
        let mut of = vec![edges[1]; n];
        of[n - 1] = edges[0];
        let cost = paid_and_polled(&|budget, stop| {
            let k = nearest(body, &of, &line, budget, stop).map_err(|e| e.kind())?;
            assert_eq!(k, Some(n - 1));
            Ok(())
        });
        assert_eq!(cost, n as u64);
    }
}

/// A round cut by one plane, two and four: with the pieces doubled the cost no more than some three times as
/// much, the shorter grants tried run out of budget, and a stop is heard before it and while it goes on.
#[test]
fn more_cuts_and_pieces_are_paid_for() {
    let (sheet, _) = a_ring();
    let planes: Vec<(usize, Cut)> = [0.0_f64, 2.0, 1.0, 3.0]
        .into_iter()
        .enumerate()
        .map(|(k, q)| {
            let t = 0.2 + q * core::f64::consts::FRAC_PI_2;
            let out = Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
            let at = Point3::new(0.0, 0.0, 0.0) + out * 9.0;
            (k, Cut { at, normal: -out })
        })
        .collect();
    let mut last = 0;
    for n in [1, 2, 4] {
        let cost = paid_and_polled(&|budget, stop| {
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_geometry_promotion_disabled(true);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let ring = cut_back(sheet.clone(), &planes[..n], budget, &mut cx);
            let ring = ring.map_err(|e| e.kind())?.unwrap();
            assert_eq!(ring.cuts.len(), n);
            assert!(ring.cuts.values().all(|e| !e.is_empty()));
            Ok(())
        });
        assert!(last == 0 || cost < 3 * last, "{n}: {cost} after {last}");
        last = cost;
    }
}

/// A face that is clear of every plane but the last, which crosses it: that is told after all of them are
/// read, twice as many at some twice the cost.
#[test]
fn a_late_miss_among_the_planes_is_paid_for() {
    let (sheet, _) = a_ring();
    let across = Cut {
        at: Point3::new(0.0, 0.0, 9.9),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let clear = over_the_ring(LEANS[0], 0.3, -1.0);
    let mut last = 0;
    for n in [40, 80] {
        let mut cuts = vec![(0, clear); n];
        cuts.push((0, across));
        let cost = paid_and_polled(&|budget, stop| {
            let told = past_a_cut(&sheet.body, &cuts, [1e-6, 1e-5], budget, stop);
            assert!(told.map_err(|e| e.kind())?.is_none());
            Ok(())
        });
        let grown = 3 * last < 2 * cost && cost < 3 * last;
        assert!(last == 0 || grown, "{n}: {cost} after {last}");
        last = cost;
    }
}
