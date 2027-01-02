// Written for solidcorex.

//! What is paid for looking at a body's surfaces as 0.8.0 read them: one grant for the whole build,
//! apart from the body's own, and counted once whatever becomes of the body.

use super::*;
use scx_brep::Face;
use scx_brep::op::{NoTrace, Scratch, Settings};

/// What one look at the side of [`pin`] takes.
const LOOK: u64 = 160;

/// The pin of `tests/numbers_of_0_8`, its side here a spline that is a cylinder of radius 1.5: by
/// either rule the same surface. The file states 0.01.
fn pin() -> String {
    include_str!("../../tests/numbers_of_0_8/shallow_spline_off_its_rim.step")
        .replace("1.506", "1.5")
        .replace("1.514", "1.5")
        .replace("(0.0034999785626969584,0.,0.999993875056273)", "(0.,0.,1.)")
}

/// [`pin`] leaning over and narrowing, from radius 1.5 to 1.2 round a point 2 along x, which is no
/// simpler surface within 0.01 (leaning by 0.5 it is a cone), with an edge and a vertex of its own
/// round the top's flat: no solid until it is sewn.
fn leaning_unsewn() -> String {
    let mut text = pin();
    let mut change = |from: &str, to: &str, times: usize| {
        assert_eq!(text.matches(from).count(), times, "{from}");
        text = text.replace(from, to);
    };
    for (x, y, times) in [
        // The first corner of the net is its last, and the vertex.
        ("1.5", "0.", 3),
        ("1.5", "1.5", 1),
        ("0.", "1.5", 1),
        ("-1.5", "1.5", 1),
        ("-1.5", "0.", 1),
        ("-1.5", "-1.5", 1),
        ("0.", "-1.5", 1),
        ("1.5", "-1.5", 1),
        // The middle of the top circle.
        ("0.", "0.", 1),
    ] {
        let [a, b] = [x, y].map(|c| c.parse::<f64>().unwrap() * 0.8);
        change(
            &format!("({x},{y},4.)"),
            &format!("({:?},{b:?},4.)", a + 2.0),
            times,
        );
    }
    let long = (1.7_f64 * 1.7 + 4.0 * 4.0).sqrt();
    change("CIRCLE('',#18,1.5)", "CIRCLE('',#18,1.2)", 1);
    change(
        "#19=DIRECTION('',(0.,0.,1.))",
        &format!("#19=DIRECTION('',({:?},0.,{:?}))", 1.7 / long, 4.0 / long),
        1,
    );
    change(
        "#35=ORIENTED_EDGE('',*,*,#28,.T.);",
        "#35=ORIENTED_EDGE('',*,*,#70,.T.);\n#70=EDGE_CURVE('',#71,#71,#24,.T.);\n\
         #71=VERTEX_POINT('',#16);",
        1,
    );
    text
}

/// One build of the first body of a text.
struct Run {
    made: Result<Built>,
    /// What the body's own budget and the look at the old reading were charged.
    spent: [u64; 2],
    /// What the caller's scratch was given.
    counted: u64,
    overruns: u64,
}

/// Builds the first body of `text` under `opts`, with `held` of the look's grant gone before, and
/// `end` in place of its answer where that is given.
fn run(
    text: &str,
    opts: &ReadOptions,
    proofs: Proofs,
    held: impl Fn(u64) -> u64,
    end: Option<BuildError>,
) -> Run {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let body = crate::read(&ex, opts).unwrap().bodies.remove(0);
    let doc = Document::default();
    // A grant with an end, which the default's is not.
    let settings = Settings::new().with_proofs(proofs).with_budget(1 << 20);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    // What the caller had counted before stays.
    scratch.note_charged(7);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut spent = [0; 2];
    let made = on_body_budget(&ex, &body, &mut cx, |cx, work, mut look| {
        if let Some(look) = look.as_deref_mut() {
            look.charge(held(look.limit())).unwrap();
        }
        let made = as_asked(&ex, &body, opts, cx, work, look.as_deref_mut());
        spent = [work.used(), look.map_or(0, |l| l.used().min(l.limit()))];
        end.map_or(made, Err)
    });
    Run {
        made,
        spent,
        counted: scratch.charged() - 7,
        overruns: scratch.overruns(),
    }
}

fn old(opts: ReadOptions) -> ReadOptions {
    opts.numbering_by(Numbering::V0_8)
}

/// A side that is the same by both rules is looked at once, and the caller's count has that beside the
/// body's work, also where the build ends refused or stopped after it. Without the old numbers nothing
/// is looked at.
#[test]
fn the_look_is_counted_once_beside_the_body() {
    let text = pin();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for opts in [
            ReadOptions::default(),
            ReadOptions::default().closing_gaps(),
        ] {
            let file = run(&text, &opts, proofs, |_| 0, None);
            assert_eq!((file.spent[1], file.counted), (0, file.spent[0]));
            assert!(file.made.is_ok());

            let asked = run(&text, &old(opts), proofs, |_| 0, None);
            assert!(!asked.made.unwrap().read_since_0_8);
            assert_eq!(asked.spent[1], LOOK, "{proofs:?}");
            assert_eq!(asked.counted, asked.spent[0] + LOOK);

            for end in [
                BuildError::Cancelled,
                BuildError::Exhausted(Exhausted { limit: 1 }),
            ] {
                let ended = run(&text, &old(opts), proofs, |_| 0, Some(end));
                assert!(ended.made.is_err());
                assert_eq!(ended.counted, asked.counted);
            }

            // By way of the public call, whose body needs no second build.
            let ex = scx_p21::parse(&text).unwrap().exchange;
            let body = crate::read(&ex, &old(opts)).unwrap().bodies.remove(0);
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            build_body(&ex, &body, &old(opts), &mut cx).unwrap();
            assert_eq!(scratch.charged(), asked.counted);
        }
    }
}

/// Where the grant for the look runs out the body stands as it was, at the same work of its own, and
/// counts as one to build again for its numbers. The grant is counted to its end, and no step ran over.
#[test]
fn a_short_look_costs_no_body() {
    let (text, opts) = (pin(), old(ReadOptions::default()));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let whole = run(&text, &opts, proofs, |_| 0, None);
        let body = whole.made.unwrap().body;
        for left in [0, 1, LOOK / 2, LOOK - 1, LOOK] {
            let short = run(&text, &opts, proofs, |limit| limit - left, None);
            let made = short.made.unwrap();
            assert_eq!(format!("{:?}", made.body), format!("{body:?}"));
            assert_eq!(made.read_since_0_8, left < LOOK, "{proofs:?}, {left}");
            assert_eq!(short.spent[0], whole.spent[0]);
            assert_eq!(short.counted, short.spent[0] + short.spent[1]);
            assert_eq!(short.overruns, 0);
        }
    }
}

/// A body whose faces are read again draws on the same grant each time: sewn after a refused build, and
/// under Sample, with a side that stays a spline, proved before that. What the first look left is all
/// the next one has.
#[test]
fn every_pass_of_a_build_draws_on_one_look() {
    let text = leaning_unsewn();
    let (refused, sewn) = (
        ReadOptions::default(),
        ReadOptions::default().closing_gaps(),
    );
    let look = run(&text, &old(refused), Proofs::Prove, |_| 0, None).spent[1];
    assert!(look > 0);
    for (proofs, passes) in [(Proofs::Prove, 1), (Proofs::Sample, 2)] {
        // Refused, with the work of each pass counted.
        let got = run(&text, &old(refused), proofs, |_| 0, None);
        assert!(got.made.is_err());
        assert_eq!(got.spent[1], passes * look, "{proofs:?}");
        assert_eq!(got.counted, got.spent[0] + passes * look);

        let passes = passes + 1;
        let whole = run(&text, &old(sewn), proofs, |_| 0, None);
        let made = whole.made.unwrap();
        assert_eq!(
            (made.kind, made.body.faces().len()),
            (SolidOrSheet::Solid, 3)
        );
        let spline = |f: Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        assert_eq!(made.body.faces().filter(|f| spline(*f)).count(), 1);
        assert!(!made.read_since_0_8);
        assert_eq!(whole.spent[1], passes * look, "{proofs:?}");
        assert_eq!(whole.counted, whole.spent[0] + passes * look);

        // Enough for every look but one unit of the last.
        let left = passes * look - 1;
        let short = run(&text, &old(sewn), proofs, |limit| limit - left, None);
        assert!(short.made.unwrap().read_since_0_8);
        assert_eq!(short.spent[0], whole.spent[0]);
        assert_eq!(short.counted, short.spent[0] + short.spent[1]);
    }
}
