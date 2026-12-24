// Written for solidcorex. Apache-2.0.
//! A blend whose asked edge ends on a ball's pole (PF7287): what builds there, and the name and
//! witness of what does not.

#![allow(clippy::expect_used, clippy::panic)]

use scx_blend::{CornerKind, EndKind, InsertError, PoleLink};
use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::{cut, edge_at, frame, mm, round, union, vertex_at, with_cx};

const ARC_X: [f64; 3] = [10.0, 0.0, 48.989_794_855_663_56];
const ARC_Y: [f64; 3] = [0.0, 10.0, 48.989_794_855_663_56];

/// The ball of radius 50, its seam at `seam` degrees, with the 20 x 20 post out of its pole
/// joined or cut away.
fn on_pole(joined: bool, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let ball = with_cx(|cx| {
        scx_make::sphere(&frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]), mm(50.0), cx)
            .expect("a ball")
            .body
    });
    let post = crate::sc::block([0.0; 3], [20.0, 20.0, 75.0]);
    if joined {
        union(&ball, &post)
    } else {
        cut(&ball, &post)
    }
}

/// How a blend on the pole ends.
#[derive(Debug, PartialEq)]
enum Ends {
    Built,
    /// Refused at the pole, by its witness.
    Over,
    Rail,
    /// A loop of the ball's face misses closing by a turn: a defect, the pole told beside it.
    Open,
    /// Refused by the plan, before anything is drawn.
    RunsOut,
    FourEdges,
}

fn ends(body: &Brep, picks: &[[f64; 3]], r: f64, case: &str) -> Ends {
    let edges: Vec<_> = picks.iter().map(|&p| edge_at(body, p)).collect();
    let Err(e) = round(body, &edges, r) else {
        return Ends::Built;
    };
    let want = match &e {
        InsertError::BesidePole { .. } => ErrorKind::Defect,
        _ => ErrorKind::Unsupported,
    };
    assert_eq!(e.kind(), want, "{case}: {e:?}");
    match &e {
        InsertError::BesidePole { vertex, .. } => {
            assert_eq!(e.name(), "blend_finish", "{case}: {e:?}");
            assert_eq!(*vertex, vertex_at(body, [0.0, 0.0, 50.0]), "{case}");
            Ends::Open
        }
        InsertError::AtPole {
            vertex,
            link,
            cause,
            ..
        } => {
            assert_eq!(e.name(), "blend_at_pole");
            assert_eq!(e.row(), Some("PF7287"));
            assert_eq!(*vertex, vertex_at(body, [0.0, 0.0, 50.0]), "{case}");
            match (link, &**cause) {
                (PoleLink::Over { .. }, InsertError::Finish(..)) => Ends::Over,
                (PoleLink::Rail { .. }, InsertError::CornerSolve { .. }) => Ends::Rail,
                _ => panic!("{case}: {e:?}"),
            }
        }
        InsertError::Corner {
            kind: CornerKind::End(EndKind::RunsOut),
            ..
        } => Ends::RunsOut,
        InsertError::MixedOfFourEdges { .. } => Ends::FourEdges,
        _ => panic!("{case}: {e:?}"),
    }
}

/// Every set of the corner's edges on the pole, the seam at four places: what builds goes on
/// building, and each failure is refused by its own name, one at the pole with its witness: a
/// use run over the pole, or a rail through it. The pole left inside the face, with no seam to it,
/// is a defect until it is built. Joined or cut away, at either radius, alike.
#[test]
fn a_blend_ending_on_a_balls_pole_builds_or_names_its_failure() {
    use Ends::{Built, FourEdges, Open, Over, Rail, RunsOut};
    for joined in [true, false] {
        let up = [0.0, 0.0, if joined { 60.0 } else { 25.0 }];
        let sets = [
            &[ARC_X, ARC_Y, up][..],
            &[ARC_X, ARC_Y],
            &[ARC_X],
            &[ARC_Y],
            &[ARC_X, up],
            &[up],
        ];
        for (seam, want) in [
            (0.0, [Open, RunsOut, RunsOut, Over, RunsOut, Open]),
            (30.0, [Open, Built, Over, Over, Rail, Open]),
            (90.0, [Open, RunsOut, Over, RunsOut, Rail, Open]),
            (200.0, [Over, Built, RunsOut, RunsOut, FourEdges, Over]),
        ] {
            let body = on_pole(joined, seam);
            for r in [2.0, 4.0] {
                let case = format!("joined {joined}, seam {seam}, r {r}");
                let got = sets.map(|picks| ends(&body, picks, r, &case));
                assert_eq!(got, want, "{case}");
            }
        }
    }
}
