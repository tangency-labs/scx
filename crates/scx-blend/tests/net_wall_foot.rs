// Written for solidcorex. Apache-2.0.
//! Row `PF6951`: a blend stops on a wall standing on its face whatever form the faces have. A
//! slab's front edge blended by 1 with a wall 0.5 back from it, on the part as made and as its
//! NURBS twin (every face its NURBS image, read as the plane or cylinder it is). The band
//! reaches past the wall's foot: by default it stops on the wall carried down
//! ([`WallFoot::Stop`](scx_blend::WallFoot)), and cut under it a chamfer takes the whole of its
//! triangle.
//!
//! Closed forms, by the length: a chamfer's depth `y` in from the edge is `1 - y`, so it takes
//! `1/2`, of which `1/8` lies past 0.5; a round's is `1 - sqrt(1 - (1 - y)^2)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, RollWhy, Size, blend,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_planar::{Segment, nurbs_segments};
use scx_surface::blend::Section;

use crate::sc::{
    blended_past, block, chamfer, chamfer_cut_under, cut, cylinder, edge_at, extrude_in,
    extrude_xy, frame, mm, p2, polygon, round, sound, union, vol,
};

type By = fn(&Brep, &[EdgeId], f64) -> Result<Brep, InsertError>;

/// A chamfer and a round rolled past the foot of the wall, so stopped on the wall: by default a
/// foot that runs along the whole edge is kept (row `PF7858`), on the net twin too.
fn chamfer_past(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    blended_past(b, edges, size, Section::Chord)
}

fn round_past_foot(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    blended_past(b, edges, Size::Radius(mm(r)), Section::Circle)
}

/// How much lower than its top a ball of 1, tangent to the edge's side, stands where it passes
/// through a foot 0.5 in from the edge.
fn lowered() -> f64 {
    1.0 - 0.75_f64.sqrt()
}

/// `by` 1 on the edge at `at`, on `body` and on its net twin, takes `takes`.
fn each_form_takes(what: &str, body: &Brep, at: [f64; 3], by: By, takes: f64) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    for (form, b) in [("as made", body), ("net", &net)] {
        let what = format!("{what}, {form}");
        let out = by(b, &[edge_at(b, at)], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &out);
        let took = vol(b) - vol(&out);
        assert!((took - takes).abs() < 1e-7, "{what}: {took}, not {takes}");
    }
}

/// What a round of 1 takes over the first 0.5 from its edge, by the length.
fn round_to_the_wall() -> f64 {
    let circle = |t: f64| 0.5 * (t * (1.0 - t * t).sqrt() + scx_num::fmath::asin(t));
    0.5 - (circle(1.0) - circle(0.5))
}

/// `by` 1 on the edge at `at` of `body` as made takes `truth`, and so does its net twin (row
/// PF7037); with geometry promotion off, where no net is read as a plane, so it does by the proofs
/// `nets`, and by the others that is refused by name.
fn as_made_takes(
    what: &str,
    body: &Brep,
    at: [f64; 3],
    by: (By, bool),
    (truth, nets): (f64, &[Proofs]),
) {
    let (by, round) = by;
    let out = by(body, &[edge_at(body, at)], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(what, &out);
    let took = vol(body) - vol(&out);
    assert!((took - truth).abs() < 1e-7, "{what}: {took}, not {truth}");
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for promote in [true, false] {
            if !promote && !nets.contains(&proofs) {
                continue;
            }
            let what = format!("{what}, net, {proofs:?}, promote {promote}");
            let ask = ask_of(&net, at, round);
            let got = takes_with(&net, ask, (proofs, promote), EdgeOverflow::KeepEdges)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!((got - truth).abs() < 1e-6, "{what}: {got}, not {truth}");
        }
    }
    let refused = BOTH.into_iter().filter(|p| !nets.contains(p));
    as_nets_refused(what, body, at, round, refused);
}

/// The round or chamfer of 1 on the edge of `b` at `at`.
fn ask_of(b: &Brep, at: [f64; 3], round: bool) -> BlendAsk {
    BlendAsk {
        edges: vec![edge_at(b, at)],
        size: if round {
            Size::Radius(mm(1.0))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(1.0)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

/// The blend of 1 at `at` on the net twin, by the proofs `by`, no net read as a plane: the wall's
/// foot is judged on the nets, and the blend that would run under it is refused: into the
/// material, or as a foot not decided under Prove, whose arm proves only that a foot is clear.
fn as_nets_refused(
    what: &str,
    body: &Brep,
    at: [f64; 3],
    round: bool,
    by: impl IntoIterator<Item = Proofs>,
) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let ask = ask_of(&net, at, round);
    let doc = Document::default();
    for proofs in by {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend(&net, std::slice::from_ref(&ask), &mut cx) {
            Ok(out) => panic!(
                "{what}, {proofs:?}: takes {}",
                vol(&net) - vol(&out.done.body)
            ),
            Err(e) => assert!(is_the_wall_s(&e), "{what}, {proofs:?}: {e:?}"),
        }
    }
}

const FRONT: [f64; 3] = [30.0, 0.0, 0.0];

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn slab() -> Brep {
    block([0.0, 0.0, -10.0], [60.0, 30.0, 10.0])
}

/// The wall runs along the whole edge: a step.
#[test]
fn a_step_s_front_edge_stops_on_the_riser() {
    let step = union(&slab(), &block([0.0, 0.5, 0.0], [60.0, 29.5, 10.0]));
    each_form_takes("chamfer", &step, FRONT, chamfer_past, 60.0 * 0.375);
    each_form_takes("chamfer kept", &step, FRONT, chamfer, 60.0 * 0.25);
    each_form_takes("cut under", &step, FRONT, chamfer_cut_under, 60.0 * 0.5);
    each_form_takes(
        "round",
        &step,
        FRONT,
        round_past_foot,
        60.0 * round_to_the_wall(),
    );
    let kept = 60.0 * (round_to_the_wall() - 0.5 * lowered());
    each_form_takes("round kept", &step, FRONT, round, kept);
    // and with no net read as a plane anywhere: the section stands on the nets' own corners
    let net = scx_bodyq::nurbs_twin(&step, &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (is_round, want) in [(false, 60.0 * 0.25), (true, kept)] {
            let ask = ask_of(&net, FRONT, is_round);
            let took = takes_with(&net, ask, (proofs, false), EdgeOverflow::KeepEdges);
            let took = took.unwrap_or_else(|e| panic!("{proofs:?}, round {is_round}: {e:?}"));
            assert!((took - want).abs() < 1e-7, "{proofs:?}: {took}, not {want}");
        }
    }
}

/// The wall is a block's, 20 long in the middle of the edge.
#[test]
fn a_block_standing_near_the_edge_keeps_what_is_under_it() {
    let body = union(&slab(), &block([20.0, 0.5, 0.0], [20.0, 20.0, 5.0]));
    each_form_takes("chamfer", &body, FRONT, chamfer, 30.0 - 20.0 * 0.125);
    let past = 1.0 - PI / 4.0 - round_to_the_wall();
    let takes = 60.0 * (1.0 - PI / 4.0) - 20.0 * past;
    each_form_takes("round", &body, FRONT, round, takes);
}

/// The slab with a wall on it over x in 20..40 whose front is the arc of a parabola with ends at
/// `y = ends` and its tangents meeting at `y = apex`: a net no form of which is a plane.
fn bowed(ends: f64, apex: f64) -> Brep {
    let front = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[20.0, ends], [30.0, apex], [40.0, ends]],
        None,
    )
    .unwrap();
    let outline = [
        nurbs_segments(&front).unwrap(),
        vec![
            Segment::line(p2(40.0, ends), p2(40.0, 20.0)),
            Segment::line(p2(40.0, 20.0), p2(20.0, 20.0)),
            Segment::line(p2(20.0, 20.0), p2(20.0, ends)),
        ],
    ]
    .concat();
    union(&slab(), &extrude_xy(outline, Vec::new(), 0.0, 5.0))
}

/// What of a round's section lies past a wall `1 - a` back from its edge: `1 - sqrt(1 - t^2)`
/// over `t` in 0..a.
fn round_past(a: f64) -> f64 {
    a - 0.5 * (a * (1.0 - a * a).sqrt() + scx_num::fmath::asin(a))
}

/// `f` over `from..to` by Simpson's rule on 400 steps.
fn simpson(f: impl Fn(f64) -> f64, from: f64, to: f64) -> f64 {
    let h = (to - from) / 400.0;
    let mut sum = f(from) + f(to);
    for i in 1..400 {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(from + f64::from(i) * h);
    }
    sum * h / 3.0
}

/// The wall bows towards the edge: `y = 0.5 + s^2 / 100` at `s` along from its middle. A chamfer
/// keeps `(0.5 - s^2 / 100)^2 / 2` past it for `s^2 < 50`, which integrates to
/// `2 / 15 sqrt(50)`; a round what [`round_past`] sums to over the same. The net twin,
/// which took the whole band before, takes the same (row PF7037). With no net read as a plane the
/// chamfer does too, cut off by the wall's own net carried down (issue 1085); the round does by
/// samples, and is refused where every step has to be proved.
#[test]
fn a_curved_net_wall_is_never_cut_under() {
    let body = bowed(1.5, -0.5);
    let near = 50.0_f64.sqrt();
    let takes = 30.0 - 2.0 / 15.0 * near;
    as_made_takes("chamfer", &body, FRONT, (chamfer, false), (takes, &BOTH));
    let kept = 2.0 * simpson(|s| round_past(0.5 - s * s / 100.0), 0.0, near);
    let takes = 60.0 * (1.0 - PI / 4.0) - kept;
    as_made_takes(
        "round",
        &body,
        FRONT,
        (round, true),
        (takes, &[Proofs::Sample]),
    );
}

/// The wall bows away from the edge: `y = 1.5 - s^2 / 100`, so it stands in the band only near
/// its ends, `s` from `sqrt(50)` to 10. A chamfer keeps `(s^2 / 100 - 0.5)^2 / 2` there, which
/// integrates to `7 / 6 - 2 / 15 sqrt(50)` over both. With no net read as a plane it is refused: the
/// wall ends inside the band.
#[test]
fn a_net_wall_bowed_away_is_not_cut_under_at_its_ends() {
    let body = bowed(0.5, 2.5);
    let near = 50.0_f64.sqrt();
    let takes = 30.0 - (7.0 / 6.0 - 2.0 / 15.0 * near);
    as_made_takes("chamfer", &body, FRONT, (chamfer, false), (takes, &[]));
    let kept = 2.0 * simpson(|s| round_past(s * s / 100.0 - 0.5), near, 10.0);
    let takes = 60.0 * (1.0 - PI / 4.0) - kept;
    as_made_takes("round", &body, FRONT, (round, true), (takes, &[]));
}

/// A disc of radius `rim` with a boss of radius `boss` on it, both about one axis, and a blend of
/// `size` on the disc's rim, wider than the ledge between the two.
struct Ledge {
    rim: f64,
    boss: f64,
    size: f64,
}

impl Ledge {
    /// What a blend rolled past the foot takes from the radius `from` out, by the turn. A chamfer
    /// is `x - a` deep at `x`, `a = rim - size`; a round `size (1 - sqrt(1 - t^2))` at
    /// `x = a + size t`.
    fn past(&self, round: bool, from: f64) -> f64 {
        let (a, r) = (self.rim - self.size, self.size);
        let at = |x: f64| {
            if !round {
                return x * x * x / 3.0 - a * x * x / 2.0;
            }
            let t = (x - a) / r;
            let s = (1.0 - t * t).max(0.0).sqrt();
            let flat = a * (t - 0.5 * (t * s + scx_num::fmath::asin(t)));
            r * r * (flat + r * (0.5 * t * t + s * s * s / 3.0))
        };
        at(self.rim) - at(from)
    }

    /// What the blend takes that rests on the foot: a chamfer `size (x - boss) / (rim - boss)`
    /// deep at `x`, or the ball lowered to pass through the foot.
    fn kept(&self, round: bool) -> f64 {
        let (r, w) = (self.size, self.rim - self.boss);
        if round {
            let lowered = r - (r * r - (r - w) * (r - w)).sqrt();
            let ring = 0.5 * (self.rim * self.rim - self.boss * self.boss);
            return 2.0 * PI * (self.past(true, self.boss) - lowered * ring);
        }
        let at = |x: f64| x * x * x / 3.0 - self.boss * x * x / 2.0;
        2.0 * PI * r / w * (at(self.rim) - at(self.boss))
    }

    /// The part with its rim's centre at `o` and its boss moved `off` along x, as made and as nets.
    fn forms(&self, o: [f64; 3], axis: [f64; 3], off: f64) -> [(&'static str, Brep); 2] {
        let [x, y, z] = o;
        let [i, j, k] = axis.map(|a| 10.0 * a);
        let body = union(
            &cylinder([x - i, y - j, z - k], axis, self.rim, 10.0),
            &cylinder([x + off, y, z], axis, self.boss, 5.0),
        );
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        [("as made", body), ("net", net)]
    }

    /// The blend of the rim at `at` takes `truth` of `body` under Prove and Sample, and says of
    /// its foot what `said` holds.
    fn takes(
        &self,
        what: &str,
        body: &Brep,
        at: [f64; 3],
        (round, law): (bool, EdgeOverflow),
        (truth, said): (f64, &[NotHonoured]),
    ) {
        let mut ask = ask_of(body, at, round);
        ask.size = if round {
            Size::Radius(mm(self.size))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(self.size)))
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{what}, round {round}, {law:?}, {proofs:?}");
            let made = made_with(body, ask.clone(), (proofs, true), law);
            let done = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).done;
            sound(&what, &done.body);
            let took = vol(body) - vol(&done.body);
            assert!((took - truth).abs() < 1e-7, "{what}: {took}, not {truth}");
            let told: Vec<NotHonoured> = done
                .report
                .warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::PickNotHonoured { why } => Some(why),
                    _ => None,
                })
                .collect();
            assert_eq!(told, said, "{what}");
        }
    }
}

/// The boss is as round as the disc, 0.5 smaller, and a blend of 1 on the disc's rim is wider than
/// the ledge. By default it rests on the boss's foot, on the net twin too, whose faces are read as
/// the plane and cylinder they are (rows `PF7858` and `PF8422`); rolled past, it is cut where the
/// boss stands. The same of a leaning part and of other widths. With no net read as a plane or
/// cylinder the wall is named.
#[test]
fn a_disc_s_rim_stops_on_the_boss() {
    let up = [0.0, 0.0, 1.0];
    for (rim, boss, size, o, axis) in [
        (20.0, 19.5, 1.0, [0.0; 3], up),
        (20.0, 18.0, 3.0, [0.0; 3], up),
        (12.0, 11.0, 1.7, [31.0, -17.0, 4.0], [0.0, 0.6, 0.8]),
    ] {
        let ledge = Ledge { rim, boss, size };
        let at = |x: f64| [o[0] - x, o[1], o[2]];
        for (form, body) in &ledge.forms(o, axis, 0.0) {
            let what = format!("{rim} by {boss}, {size}, {form}");
            let foot = edge_at(body, at(boss));
            for round in [false, true] {
                // a chamfer's distance is cut short, which is said
                let stops = [NotHonoured::DistanceStopsAtEdge { edge: foot }];
                let said = if round { &[][..] } else { &stops[..] };
                let kept = (ledge.kept(round), said);
                let past = (2.0 * PI * ledge.past(round, boss), &[][..]);
                for (law, want) in [
                    (EdgeOverflow::KeepEdges, kept),
                    (EdgeOverflow::RollPast, past),
                ] {
                    ledge.takes(&what, body, at(rim), (round, law), want);
                }
            }
        }
    }
    let ledge = Ledge {
        rim: 20.0,
        boss: 19.5,
        size: 1.0,
    };
    let [(_, body), _] = ledge.forms([0.0; 3], up, 0.0);
    as_nets_refused("chamfer", &body, [-20.0, 0.0, 0.0], false, BOTH);
    as_nets_refused("round", &body, [-20.0, 0.0, 0.0], true, BOTH);
}

/// The boss 0.2 off the disc's axis: its foot is no circle about the rim's, so there is no one
/// section that rests on it, and by default too the blend rolls past, and says so, on nets as on
/// the part as made. The ledge is then 0.3 to 0.7 wide; what is taken is integrated round the turn, periodic
/// and smooth, to rounding.
#[test]
fn a_disc_s_rim_rolls_past_a_boss_off_its_axis() {
    let (off, n) = (0.2, 256);
    let ledge = Ledge {
        rim: 20.0,
        boss: 19.5,
        size: 1.0,
    };
    let forms = ledge.forms([0.0; 3], [0.0, 0.0, 1.0], off);
    for round in [false, true] {
        let truth = (0..n)
            .map(|i| {
                let turn = 2.0 * PI * f64::from(i) / f64::from(n);
                let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
                let wall = off * c + (19.5_f64 * 19.5 - off * off * s * s).sqrt();
                ledge.past(round, wall)
            })
            .sum::<f64>()
            * 2.0
            * PI
            / f64::from(n);
        for (form, body) in &forms {
            for (law, said) in [
                (EdgeOverflow::KeepEdges, &[NotHonoured::EdgeRolledPast][..]),
                (EdgeOverflow::RollPast, &[]),
            ] {
                let at = [-20.0, 0.0, 0.0];
                ledge.takes(form, body, at, (round, law), (truth, said));
            }
        }
    }
}

/// What `ask` takes of `body` under `proofs`, or the refusal.
fn takes(body: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<f64, InsertError> {
    takes_with(body, ask, (proofs, true), EdgeOverflow::KeepEdges)
}

/// [`takes`], geometry promoted or not.
fn takes_with(
    body: &Brep,
    ask: BlendAsk,
    modes: (Proofs, bool),
    edge_overflow: EdgeOverflow,
) -> Result<f64, InsertError> {
    let out = made_with(body, ask, modes, edge_overflow)?.done.body;
    sound("blended", &out);
    Ok(vol(body) - vol(&out))
}

/// `ask` made of `body`, geometry promoted or not.
fn made_with(
    body: &Brep,
    ask: BlendAsk,
    (proofs, promote): (Proofs, bool),
    edge_overflow: EdgeOverflow,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blend_with(body, &[ask], &opts, &mut cx)
}

fn is_the_wall_s(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::IntoMaterial { .. }
            | InsertError::TooLarge { .. }
            | InsertError::Unrolled {
                why: RollWhy::WallFoot { .. },
                ..
            }
    )
}

/// `ask` of the edge at `at` on `body` and its net twin is refused for the wall. By Prove, which
/// does not show the foot clear, as too large, naming the size `fits` whose contact reaches the
/// foot, less the fit margin of 0.01; by Sample, whose stations find the foot in the band, as
/// into the material, or as too large by the same size.
fn is_refused_for_the_wall(
    what: &str,
    body: &Brep,
    (at, fits): ([f64; 3], f64),
    ask: impl Fn(&Brep, EdgeId) -> BlendAsk,
) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    for (form, b) in [("as made", body), ("net", &net)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = takes(b, ask(b, edge_at(b, at)), proofs);
            let named = match (&got, proofs) {
                (Err(InsertError::TooLarge { fits: named, .. }), _) => {
                    (named - (fits - 0.01)).abs() < 1e-5
                }
                (Err(InsertError::IntoMaterial { .. }), Proofs::Sample) => true,
                _ => false,
            };
            assert!(named, "{what}, {form}, {proofs:?}: {got:?}");
        }
    }
}

/// `z` in `0..5` over the parabola's arc with ends at `(0, ends)`, `(60, ends)` and its tangents
/// meeting at `y = apex`, back to `y = 30`.
fn long_step(ends: f64, apex: f64) -> Brep {
    let foot = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, ends], [30.0, apex], [60.0, ends]],
        None,
    )
    .unwrap();
    let outline = [
        nurbs_segments(&foot).unwrap(),
        vec![
            Segment::line(p2(60.0, ends), p2(60.0, 30.0)),
            Segment::line(p2(60.0, 30.0), p2(0.0, 30.0)),
            Segment::line(p2(0.0, 30.0), p2(0.0, ends)),
        ],
    ]
    .concat();
    extrude_xy(outline, Vec::new(), 0.0, 5.0)
}

/// A sharp edge's band is wider than its size says: on a wedge of 30 degrees a round of 1 sets
/// back `cot(15 deg)` = 3.732 on the top, and a step's foot at `y = 3.375 + s^2 / 7200` (`s` from
/// the middle, 3.5 at the ends) lies in it over the whole length, more than 3 from the edge.
/// The wedge's edge runs either way along x.
#[test]
fn a_wall_in_a_sharp_edge_s_wide_band_is_judged() {
    let low = 30.0 * scx_num::fmath::tan(PI / 6.0);
    for x in [1.0, -1.0] {
        let f = frame([0.0; 3], [x, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // the frame's y is z times the sense of x
        let mut corners = [[0.0, 0.0], [30.0, -x * low], [30.0, 0.0]];
        if x < 0.0 {
            corners.reverse();
        }
        let (z0, z1) = if x > 0.0 { (0.0, 60.0) } else { (-60.0, 0.0) };
        let wedge = extrude_in(&f, polygon(&corners), Vec::new(), z0, z1);
        let body = union(&wedge, &long_step(3.5, 3.25));
        let ask = |_: &Brep, e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let fits = 3.375 * scx_num::fmath::tan(PI / 12.0);
        is_refused_for_the_wall(&format!("wedge along {x}"), &body, (FRONT, fits), ask);
    }
}

/// A chamfer 1 down the front and 4 back on the top, by its distance and angle on the front: its
/// other setback is four times the one it names. The step's foot at `y = 3.7 + s^2 / 4500`, in
/// the band, stands before the cut's far side.
#[test]
fn a_wall_in_a_distance_angle_chamfer_s_far_band_is_judged() {
    let body = union(&slab(), &long_step(3.9, 3.5));
    let ask = |b: &Brep, e| {
        let front = b
            .edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| {
                let on = b.face(f).unwrap();
                let mut ends = on.uses().flat_map(|u| u.edge().ends());
                ends.all(|v| b.vertex(v).unwrap().point().y.abs() < 1e-9)
            })
            .unwrap();
        BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(1.0),
                angle: scx_num::fmath::atan(4.0),
                along: front,
            }),
            section: Section::Chord,
        }
    };
    is_refused_for_the_wall("distance and angle", &body, (FRONT, 3.7 / 4.0), ask);
}

/// A tongue 0.75 wide and 30 long whose top runs on into a wider pad past the picked edge's end:
/// a round boss on the pad, 2 past that end and 1.5 back, whole or half, stands beside no part
/// of the band. The tongue's edge is blended as it is without the boss.
#[test]
fn a_boss_past_the_end_of_the_edge_is_no_wall_of_the_band() {
    let pad = block([30.0, -5.0, -10.0], [10.0, 25.0, 10.0]);
    let plain = union(&block([0.0, 0.0, -10.0], [30.0, 0.75, 10.0]), &pad);
    let boss = cylinder([32.0, 1.5, 0.0], [0.0, 0.0, 1.0], 0.25, 3.0);
    let half = cut(&boss, &block([31.0, 0.0, -1.0], [1.0, 4.0, 6.0]));
    // the ball rests on the tongue's far edge, its centre `sqrt(15) / 4` under it
    let under = PI / 4.0 - (0.25 - round_past(0.25));
    let round = 30.0 * (0.75 * 15.0_f64.sqrt() / 4.0 - under);
    for (what, body) in [
        ("plain", plain.clone()),
        ("boss", union(&plain, &boss)),
        ("half a boss", union(&plain, &half)),
    ] {
        let e = edge_at(&body, [15.0, 0.0, 0.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (size, section, truth) in [
                (
                    Size::Chamfer(Chamfer::Equal(mm(1.0))),
                    Section::Chord,
                    14.0625,
                ),
                (Size::Radius(mm(1.0)), Section::Circle, round),
            ] {
                let ask = BlendAsk {
                    edges: vec![e],
                    size,
                    section,
                };
                let took = takes(&body, ask, proofs)
                    .unwrap_or_else(|e| panic!("{what}, {proofs:?}, {section:?}: {e:?}"));
                assert!(
                    (took - truth).abs() < 1e-7,
                    "{what}, {proofs:?}, {section:?}: {took}, not {truth}"
                );
            }
        }
    }
}

/// The net twin of the tongue with the boss builds as the twin
/// without it does, geometry promoted or not, under Prove and Sample.
#[test]
fn a_boss_elsewhere_costs_the_net_twin_no_blend() {
    let pad = block([30.0, -5.0, -10.0], [10.0, 25.0, 10.0]);
    let plain = union(&block([0.0, 0.0, -10.0], [30.0, 0.75, 10.0]), &pad);
    let with = union(
        &plain,
        &cylinder([32.0, 1.5, 0.0], [0.0, 0.0, 1.0], 0.25, 3.0),
    );
    let [plain, with] = [plain, with].map(|b| scx_bodyq::nurbs_twin(&b, &[]).unwrap().body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for promote in [true, false] {
            for (size, section) in [
                (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
                (Size::Radius(mm(1.0)), Section::Circle),
            ] {
                let took = |b: &Brep| {
                    let ask = BlendAsk {
                        edges: vec![edge_at(b, [15.0, 0.0, 0.0])],
                        size: size.clone(),
                        section,
                    };
                    takes_with(b, ask, (proofs, promote), EdgeOverflow::KeepEdges)
                };
                let what = format!("{proofs:?}, promote {promote}, {section:?}");
                match (took(&plain), took(&with)) {
                    (Ok(a), Ok(b)) => assert!((a - b).abs() < 1e-7, "{what}: {a}, {b}"),
                    (Ok(a), Err(e)) => panic!("{what}: {a} without the boss, {e:?} with it"),
                    (Err(_), _) => {}
                }
            }
        }
    }
}

/// `size` on the edge at `at` as two chamfers, the chord of a ball and a distance, and as a
/// round, on `body` and its net twin, under Prove and Sample, geometry promoted or not: each takes
/// what stopping on the wall takes, `[chamfer, round]`. The twin takes no other amount: where
/// `builds` does not say that it builds with its planes read as planes, and wherever they are not
/// read, it is refused for the wall by name.
fn stops_or_is_refused(
    what: &str,
    body: &Brep,
    (at, size): ([f64; 3], f64),
    want: [f64; 2],
    builds: bool,
    overflow: EdgeOverflow,
) {
    let net = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let [chamfer, round] = want;
    let kinds = [
        (Size::Radius(mm(size)), Section::Chord, chamfer),
        (
            Size::Chamfer(Chamfer::Equal(mm(size))),
            Section::Chord,
            chamfer,
        ),
        (Size::Radius(mm(size)), Section::Circle, round),
    ];
    for (nets, b) in [(false, body), (true, &net)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for promote in [true, false] {
                for (size, section, want) in &kinds {
                    let what = format!("{what}, nets {nets}, {proofs:?}, {promote}, {size:?}");
                    let ask = BlendAsk {
                        edges: vec![edge_at(b, at)],
                        size: size.clone(),
                        section: *section,
                    };
                    let must = !nets || (builds && promote);
                    match takes_with(b, ask, (proofs, promote), overflow) {
                        Ok(got) => {
                            assert!((got - want).abs() < 1e-6, "{what}: {got}, not {want}");
                        }
                        Err(e) => assert!(!must && is_the_wall_s(&e), "{what}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// Row `PF7783`: a blend wider than the tread it lies on, 3 deep before the riser. Its net twin was
/// cut under the riser with nothing said (a chamfer of 3.5 left 1577.5 of the part for 1580).
#[test]
fn a_blend_wider_than_a_tread_is_not_cut_under_the_riser_on_nets() {
    let bar = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [7.0, 5.0],
            [7.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        0.0,
        20.0,
    );
    for d in [3.5, 5.0] {
        // the round's section over the tread, `x` in from the edge: `x = d - d cos a`
        let end = scx_num::fmath::acos((d - 3.0) / d);
        let round = simpson(
            |a| d * (1.0 - scx_num::fmath::sin(a)) * d * scx_num::fmath::sin(a),
            0.0,
            end,
        );
        let want = [20.0 * (3.0 * d - 4.5), 20.0 * round];
        let what = format!("bar {d}");
        stops_or_is_refused(
            &what,
            &bar,
            ([10.0, 5.0, 10.0], d),
            want,
            true,
            EdgeOverflow::RollPast,
        );
    }
}

/// Row `PF7783`: a bar on a pin of radius 8 under its middle, the bar's lower edge 10 from the
/// pin's axis blended by 3: the pin stands in the band from 2 in. What it holds up is kept, over
/// its chord `16 sin a` at `10 - 8 cos a` in. The net twin, whose pin is a curved net the route
/// into the walls does not take, was cut under the pin (35581.8579 for 35583.9624); it is refused.
#[test]
fn a_bar_s_edge_over_a_pin_is_not_cut_under_the_pin_on_nets() {
    let bar = extrude_xy(
        polygon(&[[-50.0, -10.0], [50.0, -10.0], [50.0, 10.0], [-50.0, 10.0]]),
        vec![],
        30.0,
        45.0,
    );
    let up = [0.0, 0.0, 1.0];
    let body = union(&cylinder([0.0; 3], up, 8.0, 30.0), &bar);
    let (sin, cos) = (scx_num::fmath::sin, scx_num::fmath::cos);
    let kept = |depth: &dyn Fn(f64) -> f64| {
        let end = scx_num::fmath::acos(7.0 / 8.0);
        simpson(
            |a| depth(10.0 - 8.0 * cos(a)) * 16.0 * sin(a) * 8.0 * sin(a),
            0.0,
            end,
        )
    };
    let round = |t: f64| 3.0 - (9.0 - (3.0 - t) * (3.0 - t)).sqrt();
    let want = [
        450.0 - kept(&|t| 3.0 - t),
        100.0 * 9.0 * (1.0 - PI / 4.0) - kept(&round),
    ];
    assert!(
        (vol(&body) - want[0] - 35_583.962_404).abs() < 1e-5,
        "{want:?}"
    );
    stops_or_is_refused(
        "pin",
        &body,
        ([0.0, -10.0, 30.0], 3.0),
        want,
        false,
        EdgeOverflow::KeepEdges,
    );
}
