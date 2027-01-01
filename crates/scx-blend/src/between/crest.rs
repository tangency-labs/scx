// Written for solidcorex. Apache-2.0.
//! The crest of a filling whose rounds in front and behind meet in a ridge over the gap.
//!
//! The rounds of one ball in front and behind are mirror images in the plane through both axes,
//! whatever the two walls are, so they can only cross in that plane. Where the path turns tighter
//! over the saddle than the ball itself, each arc from the saddle down to the last one of the
//! ridge ([`Track::ridge`]) reaches through the plane in a stretch about its middle, and what the
//! round behind leaves of the one in front is the two ends of the arc, from the walls to the
//! plane. The *crest* is the filling's highest line there, from wall to wall: from the contact
//! with A along the arc over the saddle itself, which lies in the plane whole, to the *tip*; from
//! there along the ridge down to its lowest point, where the last arc just touches the plane, and
//! up to the other tip; and along the saddle's arc again to the contact with B. At a tip the ridge
//! has closed to no angle: the two rounds run on smooth into each other beside it.
//!
//! Everything here is in closed form but for the roots, one unknown each.

use scx_num::fmath;
use scx_num::vector3d::Vec3;

use super::one;
use super::sheet::END;
use super::track::{Run, Track, lowest_of, root};

/// The shares of the ridge's reach along the path between which the wings may end
/// ([`super::ridge`]), and how many places between them are tried.
///
/// Nearer the saddle the ball turns tighter than its path and its round folds over itself: as far
/// as `1 / sqrt(3)` of the reach where the ridge is about to close, the ratio at any cusp of an
/// envelope, and less far under a longer ridge. The round's own net is proved free of a fold in
/// any case ([`super::sheet::sheet`]).
const JOIN: [f64; 2] = [0.65, 0.9];
const JOINS: usize = 25;

/// The share of the reach by which the wings' end is kept off the filling's other corners.
const CLEAR: f64 = 0.05;

/// How many places the crest is read at on each side.
const READ: usize = 64;

/// The least angle, in degrees, at which the crest crosses the last arc of the wings. A ridge
/// that has only just come up is nearly as flat as the round: below half a degree the wings'
/// corner on it counts as flat ([`scx_surface::Flaw::FlatCorner`]). Which of the two rounds lies
/// in front near the tip the check leaves undecided in some bodies up to 3.3 degrees; those
/// measured from this angle on have the right volume and no finding.
const OPEN: f64 = 2.0;

/// The rounds of one ball in front of the gap and behind it, that meet in a ridge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Crest {
    pub(super) track: Track<'static>,
    /// The sections, as `p` of [`Run::Over`], the crest starts at and the ridge reaches down to.
    first: f64,
    last: f64,
    /// The section the wings end on.
    pub(super) join: f64,
    /// How the crest ends over each wall.
    pub(super) ends: [Top; 2],
    /// The crest's lowest point: its place between the axes and its height.
    pub(super) lowest: [f64; 2],
}

/// How the crest ends over a wall.
#[derive(Debug, Clone, Copy)]
pub(super) enum Top {
    /// On the wall: the round runs on over it from in front to behind.
    Wall,
    /// On the filling's upper plane, at the section and the place on its arc `peak`; the round
    /// leaves the wall at the section `foot`.
    Plane { peak: [f64; 2], foot: f64 },
}

impl Top {
    /// The section the wings beside this wall start at, where they end at `join`; `None` where
    /// the crest ends below that one and they are not needed.
    pub(super) fn wing(&self, join: f64) -> Option<f64> {
        match self {
            Self::Wall => Some(0.0),
            Self::Plane { peak: [p, _], .. } => (*p < join).then_some(*p),
        }
    }
}

impl Crest {
    /// The crest of `track` between the heights `[low, high]`; `None` where there is none, or none
    /// that is built: every edge of the filling is to be longer than `least`, and the wings are
    /// to stand between the two planes ([`Self::wings_fit`]).
    pub(super) fn read(track: Track<'static>, [low, high]: [f64; 2], least: f64) -> Option<Self> {
        let [Some(a), Some(b)] = END.map(|s| track.at_level(Run::Over, s, low)) else {
            return None;
        };
        let last = track.ridge(a.max(b))?;
        // every arc before `first` stands above the upper plane whole
        let first = (track.saddle() - high - track.size).max(0.0).sqrt();
        let whole = Self {
            track,
            first,
            last,
            join: last,
            ends: [Top::Wall; 2],
            lowest: [f64::NAN; 2],
        };
        let height = |s: f64| whole.over(s).map(|p| p.z);
        let deep = lowest_of(|s| height(s).unwrap_or(f64::INFINITY), -1.0, 1.0);
        let lowest = whole.over(deep)?;
        if lowest.z > high {
            return None;
        }
        let end = |s: f64| {
            let mut below = deep;
            for k in 1..=READ {
                let at = deep + (s - deep) * k as f64 / READ as f64;
                if height(at)? > high {
                    let peak = root(|s| Some(height(s)? - high), below, at)?;
                    return Some(Top::Plane {
                        peak: [track.crest([first, last], peak)?, peak],
                        foot: track.at_level(Run::Over, s, high)?,
                    });
                }
                below = at;
            }
            Some(Top::Wall)
        };
        let [a, b] = END.map(end);
        let ends = [a?, b?];
        let starts = ends.iter().map(|end| match end {
            Top::Wall => 0.0,
            Top::Plane { peak: [p, _], .. } => *p,
        });
        let mut crest = Self {
            first: starts.fold(last, f64::min),
            ends,
            lowest: [lowest.x, lowest.z],
            ..whole
        };
        crest.join = crest.clear_join();
        for i in 0..2 {
            crest.wings_fit(i, low, least)?;
        }
        Some(crest)
    }

    /// Whether the wings on side `i`, if there are any, can be built: the ridge widens over them
    /// upwards, short of the wall, which has not closed to its own tip there; it is open by
    /// [`OPEN`] where they end; the upper plane
    /// passes each of their sections once; the lower one passes none; and the crest's piece over
    /// the saddle is longer than `least`.
    fn wings_fit(&self, i: usize, low: f64, least: f64) -> Option<()> {
        let (track, contact, end) = (self.track, *one(&END, i), *one(&self.ends, i));
        let Some(from) = end.wing(self.join) else {
            return Some(());
        };
        let start = 0.5 * from;
        let mut wider = 1.0;
        for k in 0..=READ {
            let p = start + (self.join - start) * k as f64 / READ as f64;
            let at = self.meets(p, i)? * contact;
            if at >= wider {
                return None;
            }
            wider = at;
        }
        let foot = track.foot_height(i, track.saddle() - start * start);
        let flank = track.flanks.get(i)?;
        let round = flank.flat || flank.at(foot) > least;
        let (s, once) = match end {
            Top::Wall => (contact, true),
            // the plane is followed by the sections, each passing it above its own lowest point
            Top::Plane { peak: [p, s], foot } => {
                (s, foot > p && track.falls_to(p)? * contact < s * contact)
            }
        };
        let tip = self.meets(0.0, i)?;
        let apart = (self.at(0.0, tip)? - self.at(0.0, s)?).length() > least;
        let knee = self.meets(self.join, i)?;
        let open = self.crosses(self.join, knee)? > OPEN.to_radians();
        let over = (0..=READ).all(|k| {
            let s = knee + (contact - knee) * k as f64 / READ as f64;
            self.at(self.join, s).is_some_and(|p| p.z > low + least)
        });
        (round && once && apart && open && over).then_some(())
    }

    /// The section to end the wings on: clear of those the filling's corners on the upper plane
    /// stand on, and else as near the middle of [`JOIN`] as may be.
    fn clear_join(&self) -> f64 {
        let [from, to] = JOIN;
        let mut best = (0.0, 0.5 * (from + to));
        for k in 0..=JOINS {
            // from the middle outwards, to either side in turn
            let off = 0.5 * (to - from) * k.div_ceil(2) as f64 / JOINS.div_ceil(2) as f64;
            let at = 0.5 * (from + to) + if k % 2 == 0 { off } else { -off };
            let marks = self.ends.iter().flat_map(|end| match end {
                Top::Wall => [f64::INFINITY; 2],
                Top::Plane { peak: [p, _], foot } => [*p, *foot],
            });
            let room = marks.fold(CLEAR, |room, p| room.min((p / self.last - at).abs()));
            if room > best.0 {
                best = (room, at);
            }
        }
        best.1 * self.last
    }

    /// Whether the filling ends on the upper plane at side `i`.
    pub(super) fn cut(&self, i: usize) -> bool {
        matches!(one(&self.ends, i), Top::Plane { .. })
    }

    /// The point at `s` of the arc at `p`.
    pub(super) fn at(&self, p: f64, s: f64) -> Option<Vec3> {
        Some(self.track.station(Run::Over, p)?.on_arc(s))
    }

    /// The angle at which the crest crosses the arc at `p` where it meets it at `s`.
    fn crosses(&self, p: f64, s: f64) -> Option<f64> {
        let station = self.track.station(Run::Over, p)?;
        // both run square to the ball's radius there, the crest in the plane through both axes
        let radius = station.on_arc(s) - station.centre;
        let up = fmath::hypot(radius.x, radius.z) / radius.length();
        Some(fmath::asin((station.arc_dir(s).y.abs() / up).min(1.0)))
    }

    /// The crest's point where the arc at `p` meets the plane through both axes at `s`.
    pub(super) fn in_plane(&self, p: f64, s: f64) -> Option<Vec3> {
        let at = self.at(p, s)?;
        Some(Vec3::new(at.x, 0.0, at.z))
    }

    /// The crest's point at `s`.
    pub(super) fn over(&self, s: f64) -> Option<Vec3> {
        self.in_plane(self.track.crest([self.first, self.last], s)?, s)
    }

    /// The place on the arc at `p` where the ridge passes it on side `i`.
    pub(super) fn meets(&self, p: f64, i: usize) -> Option<f64> {
        Some(*one(&self.track.ridge_at(p)?, i))
    }
}
