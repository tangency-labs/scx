// Written for solidcorex. Apache-2.0.
//! What lets a post be taken for a solid cylinder, and what the walks are paid.
use super::*;
use scx_brep::op::PlainCx;
use scx_brep::{Document, op::Done};
use scx_num::budget::Stop;

const SIDES: u32 = 200;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64, seam: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, seam).unwrap()
}
fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(at[0], at[1], at[2], Vec3::X), size.map(mm), cx)
        .unwrap()
        .body
}
fn rod(x: f64, z: f64, r: f64, h: f64, cx: &mut Cx<'_>) -> Brep {
    scx_make::cylinder(&frame(x, 0., z, Vec3::X), mm(r), mm(h), cx)
        .unwrap()
        .body
}
fn cut(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}
fn add(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, BooleanOp::Union, cx)
        .unwrap()
        .body
}
/// A cube of 20 mm, its top at z = 10, and a post of radius 3 across its rim x = 10.
fn posted(cx: &mut Cx<'_>) -> Brep {
    posted_on(10., cx)
}
/// The same with the top of the stock at `z`.
fn posted_on(z: f64, cx: &mut Cx<'_>) -> Brep {
    let stock = block([-10., -10., z - 20.], [20.; 3], cx);
    let post = rod(8., z, 3., 6., cx);
    add(&stock, &post, cx)
}
/// Moved along x by a power of two. No height changes, not in the last digit either.
fn slid(b: &Brep) -> Brep {
    let d = Document::default();
    let mut e = b.edit();
    e.transform(&Affine::translation(Vec3::X * 1_073_741_824.), &d)
        .unwrap();
    e.finish(&d).unwrap().0
}
/// A cut from below over x = 6.5 to 8.5, its roof at `at(x)`.
fn from_below(at: impl Fn(f64) -> f64, cx: &mut Cx<'_>) -> Brep {
    let [a, b] = [6.5, 8.5];
    let low = -40.;
    let p = [
        [a, -1., low],
        [b, -1., low],
        [b, 1., low],
        [a, 1., low],
        [a, -1., at(a)],
        [b, -1., at(b)],
        [b, 1., at(b)],
        [a, 1., at(a)],
    ]
    .map(|[x, y, z]| Point3::new(x, y, z));
    let f: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    scx_make::polyhedron(&p, &f, cx).unwrap().body
}
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 3.).abs() < 1e-9),
        )
        .unwrap()
        .id()
}
fn read(b: &Brep, cx: &mut Cx<'_>) -> Overhang {
    let mut budget = cx.budget();
    overhang(b, &[side(b)], Vec3::X, cx, &mut budget)
        .unwrap()
        .expect("a post across the rim")
}
fn full(b: &Brep) -> bool {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let over = read(b, cx);
    let mut budget = cx.budget();
    over.full(b, cx, &mut budget).unwrap()
}
/// A prism of [`SIDES`] sides about a line along x, its last end at `x`.
fn many_sided(x: f64, y: f64, z: f64, cx: &mut Cx<'_>) -> Brep {
    let n = SIDES as usize;
    let ring = |x: f64| {
        (0..SIDES).map(move |i| {
            let a = std::f64::consts::TAU * f64::from(i) / f64::from(SIDES);
            let (s, c) = scx_num::fmath::sin_cos(a);
            Point3::new(x, y + 5. * c, z + 5. * s)
        })
    };
    let points: Vec<_> = ring(x - 4.).chain(ring(x)).collect();
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    faces.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
    scx_make::polyhedron(&points, &faces, cx).unwrap().body
}
/// What `f` is charged. One unit less is not enough, and a stop is heard.
fn cost<T>(f: impl Fn(&mut Cx<'_>) -> Result<T, OffsetError>) -> u64 {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let before = cx.scratch.charged();
    assert!(f(cx).is_ok());
    let cost = cx.scratch.charged() - before;
    assert!(f(&mut PlainCx::with_budget(cost).cx(&d)).is_ok());
    for limit in [0, cost / 2, cost - 1] {
        let e = f(&mut PlainCx::with_budget(limit).cx(&d)).err().unwrap();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit} of {cost}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let e = f(&mut PlainCx::new().cx_stopping(&d, &stop)).err().unwrap();
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{e:?}");
    cost
}

/// Openings that bite the rim add no inner loop to a face. What they have above the foot, inside
/// the wall, keeps the post from being taken for a solid one.
#[test]
fn a_post_with_an_opening_on_the_rim_is_not_full() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = posted(cx);
    assert!(full(&b));
    for seam in [Vec3::X, -Vec3::X, Vec3::Y] {
        for z in [10., 10.4, 13.] {
            let ball = scx_make::sphere(&frame(10., 0., z, seam), mm(0.7), cx)
                .unwrap()
                .body;
            assert!(!full(&cut(&b, &ball, cx)), "ball at {z}, seam {seam:?}");
        }
        let cone = scx_make::cone(&frame(10., 0., -12., seam), [mm(1.2), mm(0.)], mm(25.), cx)
            .unwrap()
            .body;
        assert!(!full(&cut(&b, &cone, cx)), "cone, seam {seam:?}");
    }
    let drill = rod(10., -20., 0.8, 33., cx);
    assert!(!full(&cut(&b, &drill, cx)));
    let slot = block([9.4, -0.5, 9.], [1.2, 1., 1.8], cx);
    assert!(!full(&cut(&b, &slot, cx)));
}

/// What stays below the foot or beside the wall is not in the post.
#[test]
fn what_is_below_or_beside_leaves_a_post_full() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = posted(cx);
    let notch = block([9., -0.5, 4.], [5., 1., 5.], cx);
    assert!(full(&cut(&b, &notch, cx)));
    let cavity = block([-8., -8., -8.], [14., 16., 14.], cx);
    assert!(full(&cut(&b, &cavity, cx)));
    let step = block([-10., -10., 10.], [14., 20., 9.], cx);
    assert!(full(&add(&b, &step, cx)));
    let boss = rod(-4., 10., 2., 4., cx);
    assert!(full(&add(&b, &boss, cx)));
}

/// A long face wholly below the foot is walked to learn that, and each edge of it is paid.
#[test]
fn a_long_face_below_the_foot_is_paid_for() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plain = posted(cx);
    let more = many_sided(-9., 0., 0., cx);
    let long = add(&plain, &more, cx);
    let walk = |b: &Brep| {
        let over = read(b, &mut PlainCx::new().cx(&Document::default()));
        cost(|cx| {
            let mut budget = cx.budget();
            assert!(over.full(b, cx, &mut budget)?);
            Ok(())
        })
    };
    // The end's edges, and each side with its four.
    assert!(walk(&long) >= walk(&plain) + u64::from(6 * SIDES - 10));
}

/// A flat in line with the moved wall, clear of it by its last edge only, is paid edge by edge;
/// and what heals a bore leaves it what is left of one grant.
#[test]
fn a_late_miss_is_paid_from_what_is_left() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let tool = rod(8., 0., 3., 6., cx);
    let ids = [side(&tool)];
    // Its end at x = 11 touches the wall's plane there, 20 mm aside.
    let stock = many_sided(11., 25., 3., cx);
    let miss = |cx: &mut Cx<'_>| internal_contact(&tool, &stock, &ids, Vec3::ZERO, false, cx);
    assert!(!miss(cx).unwrap());
    let contact = cost(miss);
    // Every face, and every edge of the one end.
    assert!(contact >= u64::from(2 * SIDES));

    let plate = add(
        &block([-10.; 3], [20.; 3], cx),
        &many_sided(11., 13., 3., cx),
        cx,
    );
    let drill = rod(0., -20., 3., 40., cx);
    let bored = cut(&plate, &drill, cx).compact().0;
    let ids = [side(&bored)];
    // Closing a plain bore costs nothing by itself.
    let heal = |cx: &mut Cx<'_>| {
        let mut budget = cx.budget();
        for _ in 0..50 {
            super::super::tick(cx, &mut budget)?;
        }
        scx_local::delete_picks_alone(&bored, &ids, cx).map_err(OffsetError::Local)
    };
    let healed: Done<_> = heal(cx).unwrap();
    let v = Vec3::X * 8.;
    let contact = cost(|cx| internal_contact(&bored, &healed.body, &ids, v, false, cx));
    let healing = cost(heal);
    assert!(healing >= 50);
    let both = cost(|cx| untouched(&bored, &ids, v, cx, heal));
    assert!(contact >= u64::from(2 * SIDES));
    assert!(both >= healing + contact, "{both}");
}

/// A bite of 1.5 resolutions is one wherever the part stands. What ends at the foot is none.
#[test]
fn a_shallow_bite_is_seen_far_from_the_origin() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = posted(cx);
    assert!(full(&b) && full(&slid(&b)));
    let wedge = from_below(|x| 10. + (x - 7.5) / 65_536., cx);
    let bitten = cut(&b, &wedge, cx);
    assert!(!full(&bitten));
    assert!(!full(&slid(&bitten)));
    let flush = from_below(|_| 10., cx);
    let open = cut(&b, &flush, cx);
    assert!(full(&open) && full(&slid(&open)));
}

/// Exactly the resolution stays. Only what is thinner is passed over.
#[test]
fn a_bite_of_exactly_the_resolution_counts() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    // The foot at zero, where heights are exact.
    let b = posted_on(0., cx);
    let zone = b.resolution().zone().mm();
    for (depth, passed) in [(zone, false), (0.75 * zone, true), (2. * zone, false)] {
        // Highest at one end, so that the roof crosses the foot.
        let wedge = from_below(|x| depth * (x - 7.5), cx);
        let bitten = cut(&b, &wedge, cx);
        assert_eq!(full(&bitten), passed, "{depth}");
    }
}

/// A face that is no plane is read by its box, and that by all that bounds it.
#[test]
fn a_long_round_face_is_paid_before_its_box() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let ball = scx_make::sphere(&frame(0., 0., 0., Vec3::X), mm(8.), cx)
        .unwrap()
        .body;
    let prism = many_sided(10., 0., 0., cx);
    let b = cut(&ball, &prism, cx);
    let f = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)) && f.uses().count() >= SIDES as usize)
        .unwrap();
    let paid = cost(|cx| {
        let mut budget = cx.budget();
        span(f, Point3::ORIGIN, Vec3::Z, cx, &mut budget)
    });
    assert!(paid >= u64::from(3 * SIDES), "{paid}");
}

/// So are the knots of a dense edge, and the net of a dense face.
#[test]
fn dense_curves_and_nets_are_paid_before_their_boxes() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    const N: usize = 500;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let line: Vec<f64> = (0..N).map(|i| i as f64 / (N - 1) as f64).collect();
    let along = KnotVector::new(1, [vec![0.], line.clone(), vec![1.]].concat()).unwrap();
    let across = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let net = line
        .iter()
        .flat_map(|t| [0., 1.].map(|v| [10. * t, v, t * t]))
        .collect();
    let s = NurbsSurface::new(along, across, Net::new(N, 2, net).unwrap(), None).unwrap();
    let sheet = scx_make::nurbs_sheet(s, None, &mut pc.cx(&d)).unwrap().body;
    let (f, e) = (
        sheet.faces().next().unwrap(),
        sheet
            .edges()
            .max_by_key(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, .. } => knots(curve),
                scx_brep::EdgeShape::Collapsed => 0,
            })
            .unwrap(),
    );
    let edge = cost(|cx| {
        let mut budget = cx.budget();
        heights(e, Point3::ORIGIN, Vec3::Z, cx, &mut budget)
    });
    let face = cost(|cx| {
        let mut budget = cx.budget();
        span(f, Point3::ORIGIN, Vec3::Z, cx, &mut budget)
    });
    assert!(edge >= N as u64, "{edge}");
    assert!(face >= 2 * N as u64, "{face}");
}

/// The top of a cube of 8 mm on a net closed along `u`, of period 1 from the knot 2^44, trimmed
/// to the quarter of the way round that ends 1/128 past the cut. It is flat, but for `bow` in
/// the middle of what is past the cut. The trims are straight, with the net's own numbers.
fn past_the_cut(bow: f64) -> (Brep, FaceId) {
    use scx_brep::UseGeom;
    use scx_curve::Curve2;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let d = Document::default();
    let base = scx_num::fmath::powi(2., 44);
    // The numbers there are a 256th apart. The face is 64 of them wide, so `finish` finds the
    // trims on their edges at each of the points it reads.
    let past = 1. / 128.;
    let from = 0.75 + past;
    let cube = block([0.; 3], [8.; 3], &mut PlainCx::new().cx(&d));
    let body = scx_bodyq::nurbs_twin(&cube, &[]).unwrap().body;
    let f = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z == 8.))
        .unwrap();
    let (id, s, was) = (f.id(), f.surface().clone(), f.uv_box().unwrap());
    let (run, across) = (was.x_interval(), was.y_interval());
    let at = |k: f64, c: f64| {
        let on = if k < 0.5 { k + 1. - from } else { k - from };
        let t = run.min() + run.length() * on / 0.25;
        s.point(Point2::new(t, across.evaluate(c))).to_array()
    };
    // Pieces of degree two. The third goes round behind.
    let ends = [0., past, 3. * past, 0.75, from, 1.];
    let mut rows = vec![[0., 0.5, 1.].map(|c| at(ends[0], c))];
    for (i, e) in ends.windows(2).enumerate() {
        let mut middle = [0., 0.5, 1.].map(|c| {
            let [a, b] = [at(e[0], c), at(e[1], c)];
            [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]))
        });
        if i == 2 {
            middle = middle.map(|[x, y, _]| [x, y, -30.]);
        }
        if i == 0 {
            // A quarter of this is the surface's in the middle of the piece.
            middle[1][2] += 4. * bow;
        }
        rows.extend([middle, [0., 0.5, 1.].map(|c| at(e[1], c))]);
    }
    let [first, inner @ .., last] = ends.map(|k| base + k);
    let mut around = vec![first; 3];
    around.extend(inner.iter().flat_map(|&k| [k, k]));
    around.extend([last; 3]);
    let (low, high) = (across.min(), across.max());
    let net = NurbsSurface::new(
        KnotVector::new(2, around).unwrap(),
        KnotVector::new(2, vec![low, low, low, high, high, high]).unwrap(),
        Net::new(rows.len(), 3, rows.concat()).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let mut draft = body.into_draft();
    let face = draft.face_mut(id).unwrap();
    face.surface = Surface::Nurbs(std::sync::Arc::new(net));
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
            panic!("a side of the face");
        };
        let (a, b) = (interval.min(), interval.max());
        let to = [a, b].map(|t| {
            let p = curve.point(t);
            let u = if p.x > run.evaluate(0.5) {
                base + 1. + past
            } else {
                base + from
            };
            [
                u,
                if p.y > across.evaluate(0.5) {
                    high
                } else {
                    low
                },
            ]
        });
        let line = NurbsCurve::new(
            KnotVector::new(1, vec![a, a, b, b]).unwrap(),
            to.to_vec(),
            None,
        );
        *curve = Curve2::Nurbs(std::sync::Arc::new(line.unwrap()));
    }
    (draft.finish(&d).unwrap().0, id)
}

/// A strip past the cut of a closed net belongs to the face. The box the face keeps can leave it
/// out, and says nothing of a bow there.
#[test]
fn a_bow_past_the_cut_of_a_net_is_in_its_heights() {
    let foot = Point3::new(0., 0., 8.);
    for (bow, passed) in [(0., true), (1e-3, false)] {
        let (body, id) = past_the_cut(bow);
        let zone = body.resolution().zone().mm();
        let f = body.face(id).unwrap();
        let kept = f.surface_box().unwrap().span_along(foot, Vec3::Z);
        assert!(kept[1] < zone, "the kept box: {kept:?}");
        let d = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&d);
        let mut budget = cx.budget();
        let read = span(f, foot, Vec3::Z, cx, &mut budget).unwrap().unwrap();
        assert_eq!(read.heights[1] < zone, passed, "{bow}: {:?}", read.heights);
        assert!(read.heights[1] >= bow);
        // The distance from the axis is told from the same box.
        let (around, _) = read.around.unwrap();
        assert!(around.span_along(foot, Vec3::Z)[1] >= bow);
        cost(|cx| {
            let mut budget = cx.budget();
            span(f, foot, Vec3::Z, cx, &mut budget)
        });
    }
}
