// Written for solidcorex. Apache-2.0.
//! Row `PF7141`: whether a held chamfer keeps an edge where its spine's bend jumps, worked out
//! from the feet a test finds for itself, apart from the kernel.

#![allow(clippy::panic)]

use scx_blend::Blended;
use scx_brep::{EdgeId, Origin};
use scx_num::fmath;
use scx_num::vector3d::Vec3;

/// What a chamfer does at a joint of its edge: `across` is the vector from its one foot to the
/// other there, `below` and `above` how fast the two feet move (to any one parameter) before
/// the joint and after it.
pub(super) struct Joint {
    pub across: Vec3,
    pub below: [Vec3; 2],
    pub above: [Vec3; 2],
    /// The least radius the edge itself bends to beside the joint.
    pub own: f64,
}

impl Joint {
    /// The most the chamfer's normal turns by, anywhere along its section.
    fn turn(&self) -> f64 {
        (0..=1000)
            .map(|k| {
                let v = f64::from(k) / 1000.0;
                let [m, n] = [self.below, self.above]
                    .map(|s| self.across.cross(s[0] * (1.0 - v) + s[1] * v));
                m.cross(n).length() / (m.length() * n.length())
            })
            .fold(0.0, f64::max)
    }

    /// How far the chamfer opens at the joint: the turn over the section's length.
    pub fn opens(&self) -> f64 {
        self.turn() * self.across.length()
    }

    /// The radius a chamfer fitted to `tolerance` can bend to over the joint. The two sides
    /// come to one ratio of the feet's speeds and one direction of each. A cubic that leaves its
    /// line's end by `m` of its speed drifts `4/27` of `m` times its length off the line, and
    /// turns fourfold over that length at its end.
    pub fn bend(&self, tolerance: f64) -> f64 {
        let ratio = |s: [Vec3; 2]| s[0].length() / s[1].length();
        let share = fmath::powf(ratio(self.above) / ratio(self.below), 0.25);
        let mut off: f64 = 0.0;
        let mut path: f64 = 0.0;
        for (k, (b, a)) in self.below.into_iter().zip(self.above).enumerate() {
            let (ub, ua) = (b * (1.0 / b.length()), a * (1.0 / a.length()));
            let mid = (ub + ua) * (1.0 / (ub + ua).length());
            let by = if k == 0 { share } else { 1.0 / share };
            off = off.max((mid * by - ub).length() * b.length());
            off = off.max((mid * (1.0 / by) - ua).length() * a.length());
            path = path.max(ub.cross(ua).length());
        }
        let slowest = (self.below.iter().chain(&self.above))
            .map(|v| v.length())
            .fold(f64::INFINITY, f64::min);
        let length = 27.0 / 4.0 * tolerance / off * slowest;
        length / (4.0 * self.turn().max(path))
    }

    /// Whether an edge stays at the joint: the chamfer opens there by more than `tolerance`,
    /// and turns by half a degree or more, or would bend tighter than it is wide or than its
    /// own edge does.
    pub fn stays(&self, tolerance: f64) -> bool {
        let path = (self.below.into_iter().zip(self.above))
            .map(|(b, a)| b.cross(a).length() / (b.length() * a.length()))
            .fold(0.0, f64::max);
        let half = fmath::sin(0.5_f64.to_radians());
        self.opens() > tolerance
            && (self.turn().max(path) >= half
                || self.bend(tolerance) < self.own.max(self.across.length()))
    }
}

/// The edges each face `made` made came from, in face order: every such face names the edges it is
/// the chamfer of ([`scx_blend::MadeFace::edge`]) and nothing else, no vertex a join stood at
/// (row `PF7141`: a name by a vertex would stand for every edge there).
pub(super) fn named(made: &Blended, what: &str) -> Vec<Vec<EdgeId>> {
    (made.done.changes.faces.created.iter())
        .map(|(f, from)| {
            let mut edges: Vec<EdgeId> = (from.iter())
                .map(|o| match o {
                    Origin::Edge(e) => *e,
                    o => panic!("{what}: {f:?} from {o:?}"),
                })
                .collect();
            let mut of: Vec<EdgeId> = (made.made.iter())
                .filter(|m| m.face() == *f)
                .map(scx_blend::MadeFace::edge)
                .collect();
            for x in [&mut edges, &mut of] {
                x.sort_unstable();
                x.dedup();
            }
            assert_eq!(edges, of, "{what}: {f:?}");
            edges
        })
        .collect()
}
