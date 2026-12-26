// Written for solidcorex. Apache-2.0.
//! Row PF7686: shells of a body of the CAD acid tests
//! (github.com/theironchef/cad-acid-tests, Apache-2.0), built here from its dimensions: half a
//! ring torus with a round notch in its outer side, breaking out through the rim, whose ceiling
//! the grown bore and the sunk skin take over between them once the wall is thick enough.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Refusal};
use scx_curve::{Curve, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{acos, cos, sin};
use scx_num::units::Length;
use scx_offset::{Join, shell};
use scx_surface::Surface;

use crate::sc_b11::{
    at, block, common, cut, cylinder, extrude_xy, face_at, fillet, mm, polygon, shelled, sound,
    sphere, torus, vol, with_cx,
};

/// Half a ring torus, or half a ball (`major` zero), standing on `z = 0`, with a round notch
/// broken out through its rim there, and what of its three flat edges is rounded.
#[derive(Clone, Copy)]
struct Notched {
    /// The major and tube radius.
    major: f64,
    tube: f64,
    /// The notch: its axis's distance from the torus's, its radius and its ceiling's height.
    away: f64,
    bore: f64,
    ceiling: f64,
    /// Whether the outer rim and the notch's mouth are rounded, and the inner rim, by [`ROUND`].
    outer: bool,
    inner: bool,
}

const ROUND: f64 = 0.8;

const TORUS: Notched = Notched {
    major: 30.0,
    tube: 8.0,
    away: 38.0,
    bore: 0.7,
    ceiling: 3.0,
    outer: false,
    inner: false,
};

const BALL: Notched = Notched {
    major: 0.0,
    tube: 10.0,
    away: 10.0,
    bore: 1.0,
    ceiling: 2.0,
    outer: false,
    inner: false,
};

/// The area two discs of radii `a` and `b`, their centres `d` apart, have in common.
fn common_area(a: f64, b: f64, d: f64) -> f64 {
    if a + b <= d {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let x = (d * d + a * a - b * b) / (2.0 * d);
    let part = |r: f64, h: f64| {
        r * r * acos((h / r).clamp(-1.0, 1.0)) - h * (r * r - h * h).max(0.0).sqrt()
    };
    part(a, x) + part(b, d - x)
}

impl Notched {
    /// The half torus or ball without its notch.
    fn whole(&self) -> Brep {
        let whole = if self.major > 0.0 {
            torus([0.0; 3], self.major, self.tube)
        } else {
            sphere([0.0; 3], self.tube)
        };
        cut(&whole, &block([-100.0; 3], [200.0, 200.0, 100.0]))
    }

    fn body(&self) -> Brep {
        let b = cut(
            &self.whole(),
            &cylinder(
                [0.0, self.away, -1.0],
                [0.0, 0.0, 1.0],
                self.bore,
                self.ceiling + 1.0,
            ),
        );
        let mut at = Vec::new();
        if self.outer {
            at.push([-self.major - self.tube, 0.0, 0.0]);
            at.push([0.0, self.away - self.bore, 0.0]);
        }
        if self.inner {
            at.push([self.tube - self.major, 0.0, 0.0]);
        }
        if at.is_empty() {
            b
        } else {
            fillet(&b, &at, ROUND)
        }
    }

    /// The volume of the body's inward offset by `t` (the body itself at zero), by its slices
    /// square to the axis: at each height a ring, its two circles run in where the rims are
    /// rounded, less what the bore's circle, run out at its mouth, takes of the outer one. A
    /// round about a circle has a circle's slice, its centres staying where they are as the
    /// offset shrinks it.
    fn offset(&self, t: f64) -> f64 {
        let r = self.tube - t;
        let round = ROUND - t;
        let bore = self.bore + t;
        // The rims' rounds: their centres' distance from the major circle, and the height
        // where they touch the skin.
        let out = (self.tube * (self.tube - 2.0 * ROUND)).sqrt();
        let touch = ROUND * r / (self.tube - ROUND);
        let arc = |z: f64| (round * round - (z - ROUND) * (z - ROUND)).max(0.0).sqrt();
        let slice = |z: f64| {
            let skin = (r * r - z * z).max(0.0).sqrt();
            let rim = |rounded: bool| {
                if rounded && z < touch {
                    out + arc(z)
                } else {
                    skin
                }
            };
            let outer = self.major + rim(self.outer);
            let hole = (self.major - rim(self.inner)).max(0.0);
            let b = if self.outer && z < ROUND {
                bore + round - arc(z)
            } else {
                bore
            };
            let notch = if z < self.ceiling + t {
                common_area(outer, b, self.away)
            } else {
                0.0
            };
            PI * (outer * outer - hole * hole) - notch
        };
        // Between the heights where a slice's law changes; each piece by midpoints over `x` in
        // [0, 1], its height `x - sin(2 pi x) / 2 pi` of the piece, whose rate vanishes at both
        // ends and with it the square roots there.
        let mut at = vec![t, r, (self.ceiling + t).min(r)];
        let mouth = self.away - bore - self.major;
        at.push((r * r - mouth * mouth).max(t * t).sqrt());
        if self.outer || self.inner {
            at.extend([ROUND, touch]);
        }
        at.sort_by(f64::total_cmp);
        let n = 4000;
        let step = 1.0 / f64::from(n);
        at.windows(2)
            .map(|w| {
                let &[low, top] = w else { return 0.0 };
                let high = top - low;
                (0..n)
                    .map(|k| {
                        let x = (f64::from(k) + 0.5) * step;
                        let turn = 2.0 * PI * x;
                        slice(low + high * (x - sin(turn) / (2.0 * PI))) * (1.0 - cos(turn))
                    })
                    .sum::<f64>()
                    * step
                    * high
            })
            .sum()
    }

    /// Shells the body by each wall, holding the shell Full clean, to `faces` faces and to
    /// the volume of the body less its offset, within `within`.
    fn shells(&self, case: &str, walls: &[(f64, usize)], within: f64) {
        let b = self.body();
        for &(t, faces) in walls {
            let s = shelled(&b, &[], t).unwrap_or_else(|e| panic!("{case}, wall {t}: {e:?}"));
            sound(case, &s);
            let (v, want) = (vol(&s), self.offset(0.0) - self.offset(t));
            assert_eq!(s.faces().count(), faces, "{case}, wall {t}: faces");
            assert!(
                (v - want).abs() <= within,
                "{case}, wall {t}: volume {v:.9}, want {want:.9}"
            );
        }
    }
}

/// The ceiling's offset is gone where the sunk skin stands no higher than it over the grown
/// bore, `(8 - t)^2 - (7.3 - t)^2 <= (3 + t)^2`: from a wall of 0.2243 on, where the inner
/// shell has three faces and not four.
#[test]
fn a_notch_s_shell_loses_the_ceiling_once_its_offset_is_empty() {
    TORUS.shells("notch", &[(0.2, 8), (0.25, 7), (0.6, 7), (1.0, 7)], 1e-5);
}

/// The notch's bore leaning by a millionth, within the angle an axis counts as square by, its
/// cylinder built from just under the flat and from 30000 up its axis: one cylinder,
/// so one answer. At a wall of 0.2 the skin stands at 3.230 over the grown bore, above the
/// moved ceiling at 3.2, and the ceiling stays; read at the far point's own distance from the
/// torus's axis, 38.03, it would be 3.163. At 0.25 it goes, as for the upright bore.
#[test]
fn a_leaning_notch_s_ceiling_does_not_ask_where_its_axis_starts() {
    let slab = block([-5.0, 30.0, -1.0], [10.0, 16.0, 4.0]);
    for (name, base, axis, high) in [
        ("near", [0.0, 38.0 - 1e-6, -1.0], [0.0, 1e-6, 1.0], 10.0),
        ("far", [0.0, 38.03, 30_000.0], [0.0, -1e-6, -1.0], 30_010.0),
    ] {
        let bore = common(&cylinder(base, axis, 0.7, high), &slab);
        let b = cut(&TORUS.whole(), &bore);
        for (t, faces) in [(0.2, 8), (0.25, 7)] {
            let s = shelled(&b, &[], t).unwrap_or_else(|e| panic!("{name}, wall {t}: {e:?}"));
            sound(name, &s);
            let (v, want) = (vol(&s), TORUS.offset(0.0) - TORUS.offset(t));
            assert_eq!(s.faces().count(), faces, "{name}, wall {t}: faces");
            assert!(
                (v - want).abs() <= 1e-4,
                "{name}, wall {t}: {v:.9}, {want:.9}"
            );
        }
    }
}

/// The acid test's step: the outer rim and the notch's mouth rounded by 0.8, then the inner rim
/// too.
#[test]
fn a_rounded_notch_s_shell_builds() {
    let outer = Notched {
        outer: true,
        ..TORUS
    };
    outer.shells("outer rim round", &[(0.2, 12), (0.25, 11), (0.6, 11)], 1e-5);
    let both = Notched {
        inner: true,
        ..outer
    };
    both.shells("both rims round", &[(0.6, 13), (0.7, 13)], 1e-5);
}

/// The same at a wall of 0.79, the inner shell's rounds 0.01 in radius: the volume holds and
/// the Full check finds nothing wrong, but it leaves a pair of those rounds undecided, so
/// the shell is not proved clean there.
#[test]
fn a_shell_nearly_as_thick_as_its_rounds_holds_its_volume() {
    let both = Notched {
        outer: true,
        inner: true,
        ..TORUS
    };
    let s = shelled(&both.body(), &[], 0.79).unwrap();
    let report = with_cx(|cx| scx_check::check(&s, cx, scx_check::Scope::Full).unwrap());
    assert!(report.list.is_empty(), "{report:?}");
    let (v, want) = (vol(&s), both.offset(0.0) - both.offset(0.79));
    assert!((v - want).abs() <= 1e-5, "volume {v:.9}, want {want:.9}");
}

/// A notch in a ball: its ceiling goes from a wall of `sqrt(24) - 3`, 1.899, on. The cavity's
/// floor then stands above, at and below where the ceiling's corners were.
#[test]
fn a_notch_in_a_ball_loses_its_ceiling_too() {
    BALL.shells("ball", &[(1.0, 8), (1.91, 7), (2.0, 7), (3.0, 7)], 1e-5);
}

/// The ceiling deleted by itself: the bore and the ball meet in one edge from the rim to the
/// rim, with no vertex left where the ceiling's corners were.
#[test]
fn a_deleted_ceiling_leaves_no_vertex_on_the_section() {
    let b = BALL.body();
    let ceiling = face_at(&b, [0.0, 9.5, 2.0]);
    let open = with_cx(|cx| scx_local::delete_faces(&b, &[ceiling], cx).unwrap().body);
    sound("ball, no ceiling", &open);
    assert!(open.vertices().all(|v| (v.point().z - 2.0).abs() > 0.1));
    let endless = Notched {
        ceiling: 50.0,
        ..BALL
    };
    let (v, want) = (vol(&open), endless.offset(0.0));
    assert!((v - want).abs() <= 1e-5, "volume {v:.9}, want {want:.9}");
}

/// The join the deletion ends with, on the same section between the bore and the ball held as
/// nets, cut in two curves that do not share a parameter: its pcurves are fitted anew. With a budget it is made; one that runs out in the
/// fit, or a stop, says so, not that the edges do not join, and the draft stays.
#[test]
fn a_join_cut_short_by_its_budget_says_so() {
    let b = BALL.body();
    let ceiling = face_at(&b, [0.0, 9.5, 2.0]);
    let open = with_cx(|cx| scx_local::delete_faces(&b, &[ceiling], cx).unwrap().body);
    let plane = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let flat: Vec<_> = open.faces().filter(plane).map(scx_brep::Face::id).collect();
    let open = scx_bodyq::nurbs_twin(&open, &flat).unwrap().body;
    let (edge, run) = open
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                interval,
            } if e.fins().all(|f| !flat.contains(&f.face))
                && e.fins().map(|f| f.face).collect::<BTreeSet<_>>().len() == 2 =>
            {
                Some((e.id(), *interval))
            }
            _ => None,
        })
        .unwrap();
    let doc = Document::default();
    let mut draft = open.edit();
    let pieces = [
        (
            Extent1d::new(run.min(), run.mid()).unwrap(),
            ParamShift::NONE,
        ),
        (
            Extent1d::new(run.mid(), run.max()).unwrap(),
            ParamShift::try_affine(1.0, 1.0).unwrap(),
        ),
    ];
    let cut = draft.split_edge_into(edge, &pieces).unwrap();
    let [_, v] = draft.edge(*cut.first().unwrap()).unwrap().geometry().ends;
    let mut join = |mut budget: Budget, stop: &Stop| {
        draft.join_curves_at_fitting(v, &doc, Proofs::Prove, &mut budget, stop)
    };
    let short = join(Budget::new(1), &Stop::new());
    assert!(matches!(short, Err(Refusal::Exhausted(_))), "{short:?}");
    let stop = Stop::new();
    stop.set();
    let stopped = join(Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(Refusal::Stopped)), "{stopped:?}");
    let made = join(Budget::unlimited(), &Stop::new());
    assert!(made.is_ok(), "{made:?}");
}

/// The torus and the bore as NURBS: refused or right.
#[test]
fn a_notch_s_nurbs_twin_is_refused_or_right() {
    let b = TORUS.body();
    let flat: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let twin = scx_bodyq::nurbs_twin(&b, &flat).unwrap().body;
    for t in [0.2, 0.6] {
        if let Ok(s) = shelled(&twin, &[], t) {
            let (v, want) = (vol(&s), TORUS.offset(0.0) - TORUS.offset(t));
            assert!((v - want).abs() <= 1e-3, "wall {t}: {v:.9}, want {want:.9}");
        }
    }
}

/// `b` with every face a net, shelled closed by the wall `t` under Sample, its faces read as the
/// nets they are: the shell, Full-clean.
fn nets_shelled(case: &str, b: &Brep, t: f64) -> Brep {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = shell(&twin, &[], Length::from_mm(-t), Join::Extend, &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body;
    let found = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{case}: {found:?}");
    made
}

/// Half the ring torus as NURBS faces, its rims sharp or rounded, shelled as its own faces are:
/// the offset of the skin's net is a torus, whose seam runs along the tube where the net's did
/// (row PF7833; it was laid round the axis, and the shell refused).
///
/// The void is the half disc turned about the axis, its centroid on the tube's centre by
/// symmetry (Pappus). Sharp, the half disc of radius `r = 8 - t` standing `h = t` over the tube's
/// centre has the area `r^2 acos(h / r) - h sqrt(r^2 - h^2)`. Rounded by `ROUND` it is the sharp
/// one `ROUND` deep (area `a`, perimeter `p`) grown by the ball of `ROUND - t`: the area
/// `a + p (ROUND - t) + pi (ROUND - t)^2` (Steiner).
#[test]
fn a_half_torus_of_nets_is_shelled_as_its_own_faces_are() {
    let sharp = |t: f64| {
        let r = TORUS.tube - t;
        let (half, chord) = (acos(t / r), (r * r - t * t).sqrt());
        (r * r * half - t * chord, 2.0 * r * half + 2.0 * chord)
    };
    let rounded = |t: f64| {
        let ((a, p), by) = (sharp(ROUND), ROUND - t);
        a + p * by + PI * by * by
    };
    for (rims, t) in [(false, 0.6), (false, 1.5), (true, 0.6), (true, 0.3)] {
        let mut b = TORUS.whole();
        if rims {
            let [out, inner] = [1.0, -1.0].map(|s| TORUS.major + s * TORUS.tube);
            b = fillet(&b, &[[0.0, out, 0.0], [0.0, inner, 0.0]], ROUND);
        }
        let made = nets_shelled(&format!("rounded {rims}, wall {t}"), &b, t);
        let area = if rims {
            rounded(0.0) - rounded(t)
        } else {
            sharp(0.0).0 - sharp(t).0
        };
        let (v, want) = (vol(&made), 2.0 * PI * TORUS.major * area);
        assert!(
            (v - want).abs() <= 1e-4,
            "rounded {rims}, wall {t}: {v:.9}, want {want:.9}"
        );
    }
}

/// A cone's frustum as NURBS faces, shelled closed (row PF7834): the wall and its own cap meet
/// at a crease along a side of both nets, decided there as a wall and a plane are, where the
/// search for a crossing ran to its limit. The void is the frustum whose wall is moved in by
/// `t / cos` of its lean and whose caps are moved in by `t`.
#[test]
fn a_cone_of_nets_is_shelled_as_its_own_faces_are() {
    let (r, high, lean, t) = (100.0, 200.0, 0.3_f64, 2.0);
    let made =
        with_cx(|cx| scx_make::cone(&at([0.0; 3]), [r, r - lean * high].map(mm), mm(high), cx))
            .unwrap()
            .body;
    let frustum = |a: f64, b: f64, h: f64| PI * h * (a * a + a * b + b * b) / 3.0;
    let at_height = |z: f64| r - lean * z - t * (1.0 + lean * lean).sqrt();
    let want = frustum(r, r - lean * high, high)
        - frustum(at_height(t), at_height(high - t), high - 2.0 * t);
    let v = vol(&nets_shelled("cone", &made, t));
    assert!((v - want).abs() <= 1e-3, "{v:.9}, want {want:.9}");
}

/// A block's bore, and two neighbouring ones that run into each other once grown, every face a
/// net, shelled closed (row PF7739): the bore's filling carries the block's own seams, whose
/// vertices stand on no other face, and is grown as the plain bore's is.
#[test]
fn bores_of_nets_are_shelled_as_their_own_faces_are() {
    let bore = |x: f64| cylinder([x, 20.0, 22.0], [0.0, 0.0, 1.0], 3.0, 19.0);
    let one = cut(&block([0.0; 3], [40.0; 3]), &bore(16.0));
    // the bores r 3, 18 deep; the void a block 36 less the bores r 5 from its top down to 20
    let shell_of = |n: f64, shared: f64| {
        64_000.0 - n * PI * 9.0 * 18.0 - 46_656.0 + (n * PI * 25.0 - shared) * 18.0
    };
    let v = vol(&nets_shelled("one bore", &one, 2.0));
    let want = shell_of(1.0, 0.0);
    assert!((v - want).abs() <= 1e-4, "one bore: {v:.9}, want {want:.9}");
    let two = cut(&one, &bore(24.0));
    let v = vol(&nets_shelled("two bores", &two, 2.0));
    let want = shell_of(2.0, common_area(5.0, 5.0, 8.0));
    assert!(
        (v - want).abs() <= 1e-4,
        "two bores: {v:.9}, want {want:.9}"
    );
}

/// Two and three blind bores of 3 round a drum of 50, 15 degrees apart, the first across the
/// drum's seam, every face a net, shelled closed by 2 as their own faces are (row PF7739). A bore
/// grown for the cavity ends in the drum's side, whose net closes at the seam and is not grown past
/// it; and each bore off the seam is filled though its neighbour lies in the box of the two along the axes.
///
/// The void is the cylinder of 48, 116 high, less the bores grown to 5 from 28 out to it, two neighbours
/// overlapping in twice the part of one beyond 7.5 degrees from its axis; each integral by
/// Gauss-Legendre quadrature in slices along the drum.
#[test]
fn a_drum_s_bores_of_nets_are_shelled_as_their_own_faces_are() {
    let mut body = cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 120.0);
    for (k, want) in [
        (0_i32, None),
        (1, Some(104_795.599_550)),
        (2, Some(105_747.196_113)),
    ] {
        let turn = PI * f64::from(k) / 12.0;
        let (s, c) = (sin(turn), cos(turn));
        body = cut(
            &body,
            &cylinder([50.0 * c, 50.0 * s, 20.0], [-c, -s, 0.0], 3.0, 20.0),
        );
        if let Some(want) = want {
            let v = vol(&nets_shelled(&format!("{} bores", k + 1), &body, 2.0));
            assert!(
                (v - want).abs() <= 1e-3,
                "{} bores: {v:.9}, want {want:.9}",
                k + 1
            );
        }
    }
}

/// A five-sided notch through the same rim: its ceiling's cycle runs over four walls and the
/// skin, whose ring is then its band below the rim, a whole period down the tube from where
/// the face maker writes it. The ceiling's deletion is an answer (built or refused), not a
/// defect: the ring was a loop open in uv by that period.
#[test]
fn a_ceiling_of_five_neighbours_under_a_torus_is_no_defect() {
    let sides = [
        [-1.0, 39.0],
        [-1.0, 37.0],
        [0.0, 36.5],
        [1.0, 37.0],
        [1.0, 39.0],
    ];
    let b = cut(&TORUS.whole(), &extrude_xy(polygon(&sides), -1.0, 2.0));
    let ceiling = face_at(&b, [0.0, 37.0, 2.0]);
    if let Err(e) = with_cx(|cx| scx_local::delete_faces(&b, &[ceiling], cx)) {
        assert!(!matches!(e, scx_local::LocalError::Defect(_)), "{e:?}");
    }
}
