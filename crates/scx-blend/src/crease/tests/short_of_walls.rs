// Written for solidcorex. Apache-2.0.
//! What ending a cut at a wall costs (row `PF8065`): its Booleans run on what the blend has left, and what
//! they spend is counted once, whether they end or fail.

#![allow(clippy::panic, clippy::indexing_slicing)]

use super::*;

/// A block 24 x 24 x 12 with its corner at the origin cut 2.5 back, and a box on its side at x = 0.
fn part(on: Option<([f64; 3], [f64; 3])>) -> Brep {
    let doc = Document::default();
    let mut own = scx_brep::op::PlainCx::new();
    let cx = &mut own.cx(&doc);
    let p = Point2::new;
    let corners = [
        p(2.5, 0.0),
        p(24.0, 0.0),
        p(24.0, 24.0),
        p(0.0, 24.0),
        p(0.0, 2.5),
    ];
    let sides = (0..5)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 5]))
        .collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let part = extrude(&region, &frame, Span::new(mm(0.0), mm(12.0)), cx)
        .unwrap()
        .body;
    let Some((at, size)) = on else {
        return part;
    };
    let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    let on = scx_make::block(&at, size.map(mm), cx).unwrap().body;
    boolean(&part, &on, BooleanOp::Union, cx).unwrap().body
}

/// The peg the cut meets, and a low boss in the box round the cut that it passes by.
const PEG: ([f64; 3], [f64; 3]) = ([-3.0, 3.0, 5.0], [3.0, 0.8, 0.8]);
const BESIDE: ([f64; 3], [f64; 3]) = ([-0.2, 3.6, 9.0], [0.2, 0.8, 0.8]);

/// The far edge chamfered 5.4, wider than the flat, its cuts ended at the walls on a budget of `limit`:
/// what was built, what it cost, and what the scratch has that no report carries.
fn ended(body: &Brep, limit: u64) -> (Result<Ready, InsertError>, u64, u64) {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let on_edge = |v: Point3| (v.x - 2.5).abs() + v.y.abs() < 1e-9;
    let edge = body
        .edges()
        .find(|e| on_edge(e.start().point()) && on_edge(e.end().point()))
        .unwrap()
        .id();
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(5.4))),
        section: Section::Chord,
    }];
    let free = &mut Budget::unlimited();
    let approx = doc.resolution().approx();
    let plan = crate::plan::plan(body, &asks, approx, free, &stop).unwrap();
    let overflow = *plan.overflows().first().unwrap();
    let entry = (Entry::Overflow, &Given::default());
    let ready = prepare(body, &plan, &asks, overflow, entry, free, cx).unwrap();
    let mut budget = Budget::new(limit);
    let since = cx.scratch.unreported();
    let made = short_of_walls(body, ready, &mut budget, cx);
    (made, budget.used(), cx.scratch.unreported() - since)
}

/// A boss in the box costs the look at what the cut takes and changes nothing of the cut; a peg in the cut
/// costs its end too. Each on exactly what it costs, and on no less.
#[test]
fn the_booleans_are_paid_from_what_is_left() {
    let mut last = 0;
    for (on, is_ended) in [(None, false), (Some(BESIDE), false), (Some(PEG), true)] {
        let body = part(on);
        let (made, whole, lost) = ended(&body, u64::MAX);
        let ready = made.unwrap();
        let low = (ready.tools[0].body.vertices())
            .map(|v| v.point().x)
            .fold(0.0, f64::min);
        assert_eq!(low > -1e-9, is_ended, "{on:?}: {low}");
        assert_eq!(lost, 0, "{on:?}");
        assert!(whole > last, "{on:?}: {whole} after {last}");
        last = whole;
        assert!(ended(&body, whole).0.is_ok(), "{on:?}");
        for limit in [whole - 1, whole * 3 / 4, whole / 2, whole / 4, 1] {
            let (made, used, lost) = ended(&body, limit);
            let why = made.map(|_| ());
            assert!(
                why.as_ref()
                    .is_err_and(|e| e.kind() == ErrorKind::Exhausted),
                "{on:?}, {limit}: {why:?}"
            );
            assert!(used > limit, "{on:?}, {limit}: {used}");
            assert_eq!(lost, 0, "{on:?}, {limit}");
        }
    }
}

/// A stop inside the Boolean is the blend's; another failure of it names the round's chain; and what a
/// failed one spent is taken from the budget, once.
#[test]
fn a_boolean_that_fails_is_settled_once() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (body, tool) = (
        cuboid([0.0; 3], [3.0; 3]),
        cuboid([1.0, 1.0, -1.0], [9.0; 3]),
    );
    let mut budget = Budget::new(1_000_000);
    let done = paid_whole(&mut budget, cx, |cx| {
        cx.scratch.note_unreported(700);
        Err(CreaseError::NoRound)
    });
    assert!(matches!(done, Err(CreaseError::NoRound)));
    assert_eq!((budget.used(), cx.scratch.unreported()), (700, 0));

    let fine = Resolution::new(Length::from_mm(1e-7));
    let other = fine.map(Document::with_resolution).unwrap();
    let mut own = scx_brep::op::PlainCx::new();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let foreign = scx_make::block(&frame, [2.0; 3].map(Length::from_mm), &mut own.cx(&other));
    let foreign = foreign.unwrap().body;
    let how = BooleanOp::Intersect;
    let why = step_of((&foreign, &tool), how, 3, &mut budget, cx).map(|_| ());
    assert!(
        matches!(
            why,
            Err(InsertError::Crease {
                chain: 3,
                cause: CreaseError::Boolean(_)
            })
        ),
        "{why:?}"
    );
    assert_eq!(cx.scratch.unreported(), 0);

    stop.set();
    let why = step_of((&body, &tool), how, 0, &mut budget, cx).map(|_| ());
    assert!(matches!(why, Err(InsertError::Stopped)), "{why:?}");
    assert_eq!(cx.scratch.unreported(), 0);
}
