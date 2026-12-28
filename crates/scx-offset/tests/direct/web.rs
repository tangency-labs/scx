// Written for solidcorex. Apache-2.0.
//! The tip of the web between two openings, where a bevel over them moves past it.
//!
//! The block 10 x 10 x 4 with its edge at x = 10, z = 4 beveled, and in its top two openings
//! that run into one another. Their walls meet along an upright edge short of x = 10: the tip.
use super::*;

/// Points of the Simpson sums below.
const STEPS: u32 = 2000;

/// The second opening beside the bore of radius 1 about (8.9, 5).
#[derive(Clone, Copy, Debug)]
enum Beside {
    /// A bore of radius 1 about (8.9, 5.5).
    Bore,
    /// A pocket from x = 7 to 9.9 and y = 5.3 to 6.5, right through.
    Slot,
    /// None: the bore stands about (8.9, 0.5) and opens the end at y = 0.
    End,
}

impl Beside {
    /// Where the walls meet: `x` of the tip.
    fn tip(self) -> f64 {
        let y: f64 = match self {
            Self::Bore => 0.25,
            Self::Slot => 0.3,
            Self::End => 0.5,
        };
        8.9 + (1. - y * y).sqrt()
    }

    /// The length along y of the web's tip at `x` past the edge.
    fn web(self, x: f64) -> f64 {
        let half = (1. - (x - 8.9) * (x - 8.9)).max(0.).sqrt();
        match self {
            Self::Bore => 0.5 - 2. * half,
            Self::Slot => 0.3 - half,
            Self::End => 0.5 - half,
        }
    }

    /// What of the bevel from `lo` to `hi` lies over the openings, the web between them not
    /// counted out: the moment of their length along y about `lo`.
    fn open(self, lo: f64) -> f64 {
        // over u with x = hi - (hi - lo) u^2, smooth where a circle ends
        let part = |lo: f64, from: f64, to: f64, len: &dyn Fn(f64) -> f64| {
            if to <= from {
                return 0.;
            }
            let at = |u: f64| {
                let x = to - (to - from) * u * u;
                (x - lo) * len(x) * 2. * u * (to - from)
            };
            let n = f64::from(STEPS);
            let sum: f64 = (0..=STEPS)
                .map(|i| {
                    let w = match i {
                        0 | STEPS => 1.,
                        i if i % 2 == 1 => 4.,
                        _ => 2.,
                    };
                    w * at(f64::from(i) / n)
                })
                .sum();
            sum / (3. * n)
        };
        let half = |x: f64| (1. - (x - 8.9) * (x - 8.9)).max(0.).sqrt();
        let all = part(lo, lo, 9.9, &|x| match self {
            Self::Bore => 0.5 + 2. * half(x),
            Self::Slot => 1.5 + half(x),
            Self::End => 0.5 + half(x),
        });
        all - part(lo, lo.max(self.tip()), 9.9, &|x| self.web(x))
    }

    fn cut(self, cx: &mut Cx<'_>) -> Brep {
        let subtract = scx_boolean::BooleanOp::Subtract;
        let mut b = scx_make::block(&frame(0., 0., 0.), [mm(10.), mm(10.), mm(4.)], cx)
            .unwrap()
            .body;
        let round = |y: f64, cx: &mut Cx<'_>| {
            scx_make::cylinder(&frame(8.9, y, -1.), mm(1.), mm(6.), cx)
                .unwrap()
                .body
        };
        let tools = match self {
            Self::Bore => vec![round(5., cx), round(5.5, cx)],
            Self::Slot => {
                let size = [mm(2.9), mm(1.2), mm(6.)];
                let slot = scx_make::block(&frame(7., 5.3, -1.), size, cx).unwrap();
                vec![round(5., cx), slot.body]
            }
            Self::End => vec![round(0.5, cx)],
        };
        for t in tools {
            b = scx_boolean::boolean(&b, &t, subtract, cx).unwrap().body;
        }
        b
    }
}

/// The edge of `b` at x = 10, z = 4.
fn far_edge(b: &Brep) -> EdgeId {
    let on = |v: scx_brep::Vertex<'_>| {
        let p = v.point();
        (p.x - 10.).abs() < 1e-8 && (p.z - 4.).abs() < 1e-8
    };
    let mut edges = b.edges();
    edges.find(|e| on(e.start()) && on(e.end())).unwrap().id()
}

/// `b` with the bevel of width `w` put on that edge, and the bevel.
fn beveled(b: &Brep, w: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let ask = BlendAsk {
        edges: vec![far_edge(b)],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(w))),
        section: Section::Chord,
    };
    let out = scx_blend::blend(b, &[ask], cx).unwrap().done.body;
    let id = slope(&out);
    (out, id)
}

fn slope(b: &Brep) -> FaceId {
    let mut at = b.faces().filter(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let z = p.frame().z().as_vec();
        let end = |u: scx_brep::Use<'_>| (u.start().point().x - 10.).abs() < 1e-7;
        z.x.abs() > 0.1 && z.z.abs() > 0.1 && f.uses().any(end)
    });
    let id = at.next().unwrap().id();
    assert!(at.next().is_none());
    id
}

/// The outward move that takes a bevel from width `a` to `b`.
fn from_to(a: f64, b: f64) -> Motion {
    Motion::Offset(mm((a - b) * core::f64::consts::FRAC_1_SQRT_2))
}

/// `b` with its edges stored the other way: none, all or every second one.
fn stored(b: Brep, turn: Option<usize>) -> Brep {
    let Some(step) = turn else { return b };
    let mut d = b.edit();
    for e in b.edges().step_by(step) {
        d.turn_edge(e.id());
    }
    d.finish(&Document::default()).unwrap().0
}

const STORED: [Option<usize>; 3] = [None, Some(1), Some(2)];

/// From 0.25 the bevel goes past the tip, on, and back over it, and is the bevel made at each
/// width at once: with a piece of the top on the web while the tip stands clear of the bevel.
/// Past it by less than the zone there is no such piece yet, and there is by the next move. Past it
/// by little more the piece would be too narrow to tell its sides apart, and the move is refused.
#[test]
fn a_webs_tip_ends_on_the_top_where_a_bevel_moves_past_it() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let all = [Beside::Bore, Beside::Slot, Beside::End];
    for (beside, turn) in all.into_iter().flat_map(|b| STORED.map(|t| (b, t))) {
        let stock = beside.cut(cx);
        let whole = valid(&stock, cx);
        let (b, mut id) = beveled(&stock, 0.25, cx);
        let mut b = stored(b, turn);
        let few = b.faces().len();
        let mut at = 0.25;
        let clear = 10. - beside.tip();
        let thin = direct::move_faces(&b, &[id], from_to(at, clear - 1.2e-5), cx);
        let thin = format!("{:?}", thin.unwrap_err());
        assert!(thin.contains("WebOver"), "{beside:?}: {thin}");
        let (far, bare) = (clear - 1e-3, clear - 6e-6);
        for w in [far, 0.105, clear + 0.01, 0.25, bare, far] {
            let made = direct::move_faces(&b, &[id], from_to(at, w), cx)
                .unwrap_or_else(|e| panic!("{beside:?} {at} to {w}: {e:?}"));
            no_tool(&made.changes);
            let want = whole - 5. * w * w + beside.open(10. - w);
            let got = valid(&made.body, cx);
            assert!(
                (got - want).abs() < 2e-9,
                "{beside:?} {w}: {got} for {want}"
            );
            let past = usize::from(w < bare);
            assert_eq!(made.body.faces().len(), few + past, "{beside:?} {w}");
            assert_eq!(made.changes.faces.kept(id), [slope(&made.body)]);
            (id, b, at) = (slope(&made.body), stored(made.body, turn), w);
        }
    }
}

/// The bevel moved out until the web stands as high as the zone, to the last bits: that it stands
/// over the top is neither shown nor ruled out, and the move is made and says so once. It says
/// nothing where the web is shown to be lower.
#[test]
fn a_web_as_high_as_the_zone_is_made_and_said() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let stock = Beside::Bore.cut(cx);
    let (b, id) = beveled(&stock, 0.25, cx);
    let clear = 10. - Beside::Bore.tip();
    let low = direct::move_faces(&b, &[id], from_to(0.25, clear - 6e-6), cx).unwrap();
    assert_eq!(low.report.warnings, []);
    let mut said = 0;
    for i in -40..40 {
        // steps of about half a last bit of a height near 4
        let w = clear - 1e-5 + f64::from(i) * 4e-16;
        // A corner over the zone is a tip too narrow to cut.
        let Ok(made) = direct::move_faces(&b, &[id], from_to(0.25, w), cx) else {
            continue;
        };
        assert_eq!(made.body.faces().len(), b.faces().len());
        let [one] = made.report.warnings[..] else {
            assert_eq!(made.report.warnings, [], "{i}");
            continue;
        };
        let WarningKind::WebTipUnread { face } = one.kind else {
            panic!("{one:?}");
        };
        let Entity::Vertex(at) = one.entity else {
            panic!("{one:?}");
        };
        let at = b.vertex(at).unwrap().point();
        assert!((at.x - Beside::Bore.tip()).abs() < 1e-8, "{at:?}");
        assert!(
            matches!(b.face(face).unwrap().surface(), Surface::Plane(p) if p.frame().origin().z > 3.9)
        );
        said += 1;
    }
    assert!(said > 0);
}

/// The replacement and the cut of the tip after it are on one budget: none under the work reported
/// makes the move, and one a little over it does.
#[test]
fn a_tip_is_cut_on_the_budget_of_the_move() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let stock = Beside::Bore.cut(cx);
    let (b, id) = beveled(&stock, 0.25, cx);
    let Surface::Plane(p) = b.face(id).unwrap().surface() else {
        unreachable!()
    };
    let f = p.frame();
    let by = Vec3::new(0.07, 0., 0.07);
    let frame = Frame::new(f.origin() + by, f.z().as_vec(), f.x().as_vec()).unwrap();
    let to = [(id, Surface::Plane(scx_surface::Plane::new(frame)))];
    let run = |limit: u64| {
        let mut plain = PlainCx::with_budget(limit);
        let cx = &mut plain.cx(&doc);
        let done = scx_local::replace_faces(&b, &to, cx)?;
        let own = done.report.work;
        let done = scx_local::without_web_tips(&b, done, cx)?;
        assert_eq!(done.body.faces().len(), b.faces().len() + 1);
        Ok::<_, scx_local::LocalError>((own, done.report.work))
    };
    let (own, work) = run(u64::MAX).unwrap();
    assert!(work > own, "{own} {work}");
    for limit in own..work {
        let short = run(limit).map_err(|e| e.kind());
        assert_eq!(short, Err(scx_num::error::ErrorKind::Exhausted), "{limit}");
    }
    let least = (work..work + 256).find_map(|l| run(l).ok());
    assert_eq!(least, Some((own, work)));
}

/// The other way about: two bosses that run into one another stand in the corner of a floor and a
/// wall, through the bevel there. Moved into the material it may not take the floor out from
/// between them.
#[test]
fn a_groove_between_bosses_ends_on_the_floor_where_a_bevel_moves_past_it() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let union = scx_boolean::BooleanOp::Union;
    let mut stock = scx_make::block(&frame(0., 0., 0.), [mm(10.), mm(10.), mm(4.)], cx)
        .unwrap()
        .body;
    let wall = scx_make::block(&frame(10., 0., 0.), [mm(4.), mm(10.), mm(8.)], cx).unwrap();
    let boss = |y: f64, cx: &mut Cx<'_>| {
        scx_make::cylinder(&frame(8.9, y, 0.), mm(1.), mm(7.), cx)
            .unwrap()
            .body
    };
    for t in [wall.body, boss(5., cx), boss(5.5, cx)] {
        stock = scx_boolean::boolean(&stock, &t, union, cx).unwrap().body;
    }
    let whole = valid(&stock, cx);
    let (first, id) = beveled(&stock, 0.25, cx);
    for turn in STORED {
        let b = stored(first.clone(), turn);
        let made = direct::move_faces(&b, &[id], from_to(0.11, 0.25), cx).unwrap();
        no_tool(&made.changes);
        let want = |w: f64| whole + 5. * w * w - Beside::Bore.open(10. - w);
        assert!((valid(&made.body, cx) - want(0.11)).abs() < 2e-9);
        assert_eq!(made.body.faces().len(), b.faces().len() + 1);
        let to = slope(&made.body);
        let filled = stored(made.body, turn);
        let back = direct::move_faces(&filled, &[to], from_to(0.25, 0.11), cx).unwrap();
        assert!((valid(&back.body, cx) - want(0.25)).abs() < 2e-9);
        assert_eq!(back.body.faces().len(), b.faces().len());
    }
}

/// A ridge on the floor of the bores, its roof through the level of the top. Beside the tip the
/// block that cuts the tip off would trim it, and the move is refused; 1 mm off it is left whole.
#[test]
fn a_tip_is_not_cut_off_with_a_piece_of_another_face_beside_it() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (x, clear) in [(9.845, false), (8.845, true)] {
        let mut stock = scx_make::block(&frame(0., 0., 0.), [mm(10.), mm(10.), mm(4.)], cx)
            .unwrap()
            .body;
        for y in [5., 5.5] {
            let bore = scx_make::cylinder(&frame(8.9, y, 1.), mm(1.), mm(6.), cx).unwrap();
            let cut = scx_boolean::BooleanOp::Subtract;
            stock = scx_boolean::boolean(&stock, &bore.body, cut, cx)
                .unwrap()
                .body;
        }
        let at = |u: f64, v: f64| scx_num::vector2d::Point2::new(u, v);
        let gable = [
            at(0., 0.),
            at(0.015, 0.),
            at(0.015, 3.49),
            at(0.0075, 3.51),
            at(0., 3.49),
        ];
        let sides = (0..5).map(|i| scx_planar::Segment::line(gable[i], gable[(i + 1) % 5]));
        let gable = scx_planar::Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let on = Frame::new(Point3::new(x, 5.26, 0.5), -Vec3::Y, Vec3::X).unwrap();
        let long = scx_make::Span::new(mm(0.), mm(0.02));
        let ridge = scx_make::extrude(&gable, &on, long, cx).unwrap().body;
        let union = scx_boolean::BooleanOp::Union;
        stock = scx_boolean::boolean(&stock, &ridge, union, cx)
            .unwrap()
            .body;
        let whole = valid(&stock, cx);
        let of = |b: &Brep| b.faces().len();
        // the bevel's foot at x = 9.865, short of the tip and clear of the ridge
        let from = 0.135;
        let (b, id) = beveled(&stock, from, cx);
        let made = direct::move_faces(&b, &[id], from_to(from, 0.11), cx);
        if clear {
            let made = made.unwrap().body;
            let want = whole - 5. * 0.11 * 0.11 + Beside::Bore.open(9.89);
            assert!((valid(&made, cx) - want).abs() < 2e-9);
            assert_eq!(of(&made), of(&b) + 1);
        } else {
            let e = format!("{:?}", made.unwrap_err());
            assert!(e.contains("WebOver"), "{e}");
        }
    }
}
