// Written for solidcorex. Apache-2.0.
//! Row PF13824: a post with a round arm, rounded where their sides meet and round its rims, and the
//! rims' rounds run along the first round for a stretch. Shelled through the arm's flat end, every
//! round moves in place: the stretch is the ball of its size less the wall on the moved walls.
//!
//! The volumes are no kernel's: the flux of `(0, 0, z)` through each face by Gauss quadrature, each
//! round given by its ball's centres (the root's on the two cylinders' offsets, the stretch's on the
//! root's and the cap's), the outer skin less the cavity's.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Finding, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;
use scx_surface::{Flaw, Surface};

use crate::sc_b11::{edge_at, face_at, frame, inside, mm, vol};

/// The post's radius, the arm's, the arm's height and how far it reaches.
const POST: f64 = 12.0;
const ARM: f64 = 7.0;
const HIGH: f64 = 12.0;
const LONG: f64 = 24.0;

fn under<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = scx_brep::Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn sampled() -> Settings {
    Settings::new().with_proofs(Proofs::Sample)
}

/// What is asked: the round where the sides meet, the rims', the post's height, the wall, and how far
/// the post's seam and the arm's are turned.
#[derive(Debug, Clone, Copy)]
struct Ask {
    root: f64,
    rim: f64,
    top: f64,
    wall: f64,
    seams: [f64; 2],
}

const fn ask(root: f64, rim: f64, top: f64, wall: f64) -> Ask {
    Ask {
        root,
        rim,
        top,
        wall,
        seams: [0.0; 2],
    }
}

impl Ask {
    /// The post, rounded by sampled traces: the proved trace of a rim's stretch is not decided yet.
    fn body(&self) -> Brep {
        let [post, arm] = self.seams;
        let post = frame([0.0; 3], [0.0, 0.0, 1.0], [cos(post), sin(post), 0.0]);
        let arm = frame(
            [0.0, 0.0, HIGH],
            [0.0, -1.0, 0.0],
            [cos(arm), 0.0, sin(arm)],
        );
        let pipe = |f, r, l| {
            under(sampled(), |cx| scx_make::cylinder(&f, mm(r), mm(l), cx))
                .unwrap()
                .body
        };
        let (post, arm) = (pipe(post, POST, self.top), pipe(arm, ARM, LONG));
        let b = under(sampled(), |cx| boolean(&post, &arm, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let round = |b: &Brep, at: &[[f64; 3]], r: f64| {
            let ask = BlendAsk {
                edges: at.iter().map(|&p| edge_at(b, p)).collect(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let settings = Settings::new().with_proofs(Proofs::Sample);
            under(settings, |cx| blend(b, &[ask], cx))
                .unwrap()
                .done
                .body
        };
        let b = round(&b, &[[0.0, -POST, HIGH + ARM]], self.root);
        let rims = [[0.0, POST, self.top], [0.0, POST, 0.0]];
        round(&b, &rims, self.rim)
    }

    /// Shells `b`, this body or a copy of it, and holds the result to `want`.
    fn shelled(&self, b: &Brep, settings: Settings, want: f64, name: &str) {
        let name = format!("{self:?} {name}");
        let open = face_at(b, [0.0, -LONG, HIGH]);
        let made = under(settings, |cx| {
            shell(b, &[open], mm(-self.wall), Join::Extend, cx)
        });
        let made = match made {
            Ok(done) => done.body,
            Err(e) => panic!("{name}: {e:?}"),
        };
        // the net of a round that moved in place stands beside the faces it is tangent to on samples:
        // the sampled check settles the pairs, the proved one finds nothing wrong
        let checked = |proofs: Proofs| {
            let settings = Settings::new().with_proofs(proofs);
            under(settings, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap()
        };
        let report = checked(Proofs::Sample);
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{name}: {report:?}"
        );
        // a copy's proved check runs for minutes
        if !name.contains("copy") {
            let report = checked(Proofs::Prove);
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "{name}: {report:?}"
            );
        }
        // both skins stand within the zone of their places: 1e-5 over some 5500 mm2, and no more
        let v = vol(&made);
        assert!((v - want).abs() < 1.0e-4, "{name}: {v}, not {want}");
        if HIGH - ARM - self.root >= self.rim {
            // the rims pass clear of the root's round
            return;
        }
        // the lower stretch's ball under the arm, and where its wall's two skins stand
        let root = Point3::new(0.0, -POST - self.root, HIGH - ARM - self.root);
        let z = self.rim;
        let reach = self.root + self.rim;
        let ball = Point3::new(
            0.0,
            root.y + (reach * reach - (root.z - z) * (root.z - z)).sqrt(),
            z,
        );
        let out = (-Vec3::Z + (root - ball) * (1.0 / reach))
            .normalized()
            .unwrap()
            .as_vec();
        for (off, solid) in [
            (0.02, false),
            (-0.02, true),
            (0.02 - self.wall, true),
            (-0.02 - self.wall, false),
        ] {
            let p = ball + out * (self.rim + off);
            assert_eq!(
                inside(&made, [p.x, p.y, p.z]),
                solid,
                "{name}: {off} off the stretch"
            );
        }
        // what stands on samples says so. A copy has no round of its own, only splines, so none of its
        // faces owes: there the mark is that of an edge decided at samples, between two splines
        let copy = name.contains("copy");
        let spline = |f| matches!(made.face(f).unwrap().surface(), Surface::Nurbs(_));
        assert!(!copy || b.faces().all(|f| matches!(f.surface(), Surface::Nurbs(_))));
        let owes = made.edges().any(|e| {
            let moved = e.accuracy().is_some_and(|r| {
                matches!(
                    r.basis.lead(),
                    Basis::Sampled {
                        owed: Owed::MovedRound
                    }
                )
            });
            moved && (!copy || e.fins().all(|fin| spline(fin.face)))
        });
        assert!(owes, "{name}: no edge owes its moved round");
    }

    fn holds(&self, want: f64) {
        let b = self.body();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new().with_proofs(proofs);
            self.shelled(&b, settings, want, &format!("{proofs:?}"));
        }
    }

    fn copy_holds(&self, want: f64) {
        let b = nurbs_twin(&self.body(), &[]).unwrap().body;
        let settings = sampled().with_geometry_promotion_disabled(true);
        self.shelled(&b, settings, want, "copy");
    }
}

/// Both rims run along the root's round.
#[test]
fn a_rims_round_along_the_roots_round_moves_in() {
    ask(4.5, 2.5, 24.0, 1.0).holds(2748.270137);
}

#[test]
fn a_smaller_rim_round_moves_in() {
    ask(4.5, 1.5, 24.0, 0.5).holds(1451.826680);
}

#[test]
fn a_rim_round_larger_than_the_roots_moves_in() {
    ask(2.0, 3.5, 24.0, 1.0).holds(2691.117912);
}

/// The lower rim alone runs along it.
#[test]
fn one_rim_of_a_taller_post_runs_along_the_roots_round() {
    ask(4.5, 2.5, 30.0, 1.0).holds(3180.471912);
}

/// The post's seam and the arm's turned, so that the root's round and the arm part their edge in two.
/// In the last, the arm's seam ends 0.5 beside the place where that edge closes.
/// By samples: the proof of the strip beside the torus is left undecided.
#[test]
fn the_seams_of_the_post_and_the_arm_change_nothing() {
    for seams in [[0.6131, 2.5285], [0.0, 0.55]] {
        let ask = Ask {
            seams,
            ..ask(4.5, 2.5, 24.0, 1.0)
        };
        ask.shelled(&ask.body(), sampled(), 2748.270137, "sampled");
    }
}

/// Every face a spline: the round at the root is a net beside two nets.
#[test]
fn a_spline_copy_moves_in_as_the_post_itself() {
    ask(4.5, 2.5, 24.0, 1.0).copy_holds(2748.270137);
}

/// Issue #4624: a narrower round at the arm, whose copy was refused.
#[test]
fn a_spline_copy_with_a_narrow_round_at_the_arm_moves_in() {
    ask(2.0, 2.5, 24.0, 1.0).copy_holds(2757.460383);
}

/// Seams turned so that the copy of a rim's torus is cut a hair past the quarter of its tube: its last
/// span is 2e-7 wide, which the check names on the copy itself before the shell. The moved face's net
/// turned back over that sliver, and the shell handed out a fold the copy did not have.
#[test]
fn a_spline_copy_cut_a_hair_past_a_knot_gains_no_fold() {
    let ask = Ask {
        seams: [-1.2, -0.9],
        ..ask(4.5, 2.5, 24.0, 1.0)
    };
    let b = nurbs_twin(&ask.body(), &[]).unwrap().body;
    let found = |b: &Brep| {
        under(sampled(), |cx| scx_check::check(b, cx, Scope::Full))
            .unwrap()
            .list
    };
    let before = found(&b);
    let open = face_at(&b, [0.0, -LONG, HIGH]);
    let settings = sampled().with_geometry_promotion_disabled(true);
    let made = under(settings, |cx| {
        shell(&b, &[open], mm(-ask.wall), Join::Extend, cx)
    });
    let made = made.unwrap().body;
    assert!((vol(&made) - 2748.270137).abs() < 1.0e-4);
    let after = found(&made);
    let fold = |f: &Finding| {
        matches!(
            f,
            Finding::SurfaceFlaw {
                flaw: Flaw::Folds,
                ..
            }
        )
    };
    assert!(!after.iter().any(fold), "{after:?}");
    assert!(after.iter().all(|f| before.contains(f)), "{after:?}");
}
