// Written for solidcorex. Apache-2.0.
//! What the steps of [`pair`](super::pair) read: the two faces as they stand before anything is
//! asked ([`Meeting`]), and what the pairs before kept of them ([`Kept`]). And how a step ends the
//! pair before the next ([`Ended`]).
//!
//! "Module doc" in the comments is that of [`cross`](super), here and in the steps' own modules.

use core::cell::OnceCell;
use std::collections::BTreeMap;
use std::rc::Rc;
use std::sync::Arc;

use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_ssi::general::{self, March};
use scx_surface::Surface;

use super::{
    AskedNets, Bound, Bounds, BoxKey, Corner, Halt, Joints, KeptFace, NarrowEnds, Read, Rim,
    Touching, apart_shells, band, bounds, cone, corner, corners_in, halt, pair_box,
    records_near_in, round_axis, whole,
};
use crate::clearance::{Extent, Limit};
use crate::error::CheckError;
use crate::findings::{Undecided, Why};
use crate::gaps::Found;

/// How a step ends its pair before the next one is come to.
pub(super) enum Ended {
    /// The pair has its answer: it is clean, or [`Found`] holds what was found or left open.
    Answered,
    /// The check's own end: its stop.
    Failed(CheckError),
}

impl From<CheckError> for Ended {
    fn from(e: CheckError) -> Self {
        Self::Failed(e)
    }
}

/// The speeds of faces by the face, whether they are its definition's, and the box they are over.
pub(super) type KeptAxes = BTreeMap<(FaceId, bool, BoxKey), Option<band::AxisSpeeds>>;

/// What the pairs of a list keep of their faces for the pairs after them.
pub(super) struct Kept<'n, 'b> {
    /// Each face's surface as the general intersector is asked it ([`as_asked`](super::as_asked)),
    /// made at its first pair that asks and kept for the rest (row PF3955): the same net in every
    /// pair, so `cells` keeps a net's cells for its other pairs as it keeps a face's own surface's.
    pub(super) asked: &'n AskedNets<'b>,
    /// Each face's speeds over a box it is asked over, worked out at its first pair with that box and
    /// kept for the rest ([`band::AxisSpeeds`]): a face is asked as the same surface in every pair it
    /// is in, but its box can differ with its partner ([`pair_box`]). Its bands read the same surface
    /// in every pair (its definition or its net, module doc, "Procedural faces as their nets"), keyed
    /// by whether it is the definition.
    pub(super) speeds: KeptAxes,
    /// Each NURBS face's plane or cylinder where it is proved on one
    /// ([`read_as`](super::read_as)), read at its first pair that asks and kept for the rest.
    pub(super) flats: BTreeMap<(FaceId, Read), Option<Surface>>,
    /// The bands beside long shared rims as the proof against their walls reads them ([`cone`]).
    pub(super) bands: cone::Cache,
    /// Each NURBS face's whole knot spans and its heights as the crease proof reads them
    /// ([`band::crease::Kept`]), kept for its other pairs.
    pub(super) spans: BTreeMap<FaceId, band::crease::Kept<'b>>,
    /// Each face's speeds over a box as the corner holes size it ([`band::KeptSpeeds`]), kept for its
    /// other pairs (row PF3162).
    pub(super) hole_speeds: band::KeptSpeeds,
    /// Where each face's uses are, gone through and paid for at its first corner that asks and kept
    /// for its other corners and pairs ([`corner::KeptUses`]).
    pub(super) uses: Arc<corner::KeptUses>,
    /// Each face's cells over each box it is asked over, and their box tree, as the general
    /// intersector reads them ([`general::KeptCells`], row PF3428), on each face's surface as asked,
    /// kept for its other pairs.
    pub(super) cells: general::KeptCells<'n>,
    /// Each face's other uses' pcurve boxes as its bands' tubes read them ([`band::KeptBoxes`], row
    /// PF3710), kept for its other edges and pairs.
    pub(super) boxes: band::KeptBoxes,
    /// Each face's boundary edges and their boxes ([`bounds`]), and the face's own box, read at
    /// its first pair and kept for the rest (row PF3955: the edges' enclosures were read again
    /// for every pair; row PF4464: the face's box reads every record of its rim).
    pub(super) edges: BTreeMap<FaceId, KeptFace<'b>>,
    /// Each face's bounds over the narrow ends it tries ([`super::narrow::ends_kept`]), kept for its
    /// other pairs over the same box, at any room (row PF3955).
    pub(super) narrows: NarrowEnds,
    /// Each net read about a circle's axis ([`round_axis`], row PF12382), kept for the face's other
    /// pairs.
    pub(super) turned: round_axis::Kept,
}

impl<'n, 'b: 'n> Kept<'n, 'b> {
    /// Nothing kept yet: the surfaces as asked go into `asked`, and the general intersector marches
    /// by `march`.
    pub(super) fn over(asked: &'n AskedNets<'b>, march: March) -> Self {
        Self {
            asked,
            speeds: BTreeMap::new(),
            flats: BTreeMap::new(),
            bands: cone::Cache::default(),
            spans: BTreeMap::new(),
            hole_speeds: band::KeptSpeeds::default(),
            uses: Arc::default(),
            cells: general::KeptCells::marched(march),
            boxes: band::KeptBoxes::default(),
            edges: BTreeMap::new(),
            narrows: NarrowEnds::default(),
            turned: round_axis::Kept::default(),
        }
    }
}

/// The two faces of a pair, `a` the lower id, as its steps read them, and its allowance.
pub(super) struct Meeting<'b> {
    pub(super) body: &'b Brep,
    pub(super) a: Face<'b>,
    pub(super) b: Face<'b>,
    pub(super) ia: FaceId,
    pub(super) ib: FaceId,
    /// Each face's boundary edges.
    pub(super) bounds: [Rc<Bounds<'b>>; 2],
    rims: [Rc<Rim>; 2],
    /// Each face's own box.
    pub(super) boxes: [Option<Extent3d>; 2],
    /// The widest record of the rims near where the two may meet ([`records_near_in`]).
    pub(super) near: Option<Accuracy>,
    /// Each face's accuracy, joined with `near`.
    pub(super) accs: [Accuracy; 2],
    /// The same, in mm.
    pub(super) accs_mm: [f64; 2],
    pub(super) res: Resolution,
    /// The resolution's zone, in mm.
    pub(super) zone: f64,
    /// The largest coordinate the body reaches.
    pub(super) size: f64,
    /// How far apart two points of the two may lie and be one place, in mm.
    pub(super) allowed: f64,
    /// How far out the body reaches along each axis.
    pub(super) far: Extent<'b>,
    /// The uv box the pair asks of each face ([`pair_box`]).
    pub(super) ea: Extent2d,
    pub(super) eb: Extent2d,
    /// The pair's shared vertices, read once (row PF4464: read again at each use, each read
    /// scanning both faces' uses).
    corners: OnceCell<Vec<Corner>>,
}

impl<'b> Meeting<'b> {
    /// The pair `(a, b)`, whose allowance goes into `out`. It is left open where a face's box or a
    /// boundary edge is not enclosed.
    pub(super) fn of(
        body: &'b Brep,
        [a, b]: [Face<'b>; 2],
        edges: &mut BTreeMap<FaceId, KeptFace<'b>>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let (ia, ib) = (a.id(), b.id());
        let mut kept_face = |f: Face<'b>| {
            edges
                .entry(f.id())
                .or_insert_with(|| (bounds(f), f.bounding_box(), Rc::new(Rim::of(f))))
                .clone()
        };
        let ((bounds_a, box_a, rim_a), (bounds_b, box_b, rim_b)) = (kept_face(a), kept_face(b));
        let rimmed = [(a, &*rim_a), (b, &*rim_b)];
        // Each face's accuracy joined with the records of the rim edges and vertices near where
        // the two may meet ([`records_near_in`]): the pair may cross by such an entity's miss.
        let near = records_near_in(rimmed, [box_a, box_b], body.resolution().zone().mm());
        // perf: Face::accuracy reads every use. The face is unchanged
        // across pairs, only the records near this meeting vary.
        let accs = rimmed.map(|(_, rim)| match (rim.accuracy, near) {
            (Some(x), Some(n)) => {
                if n > x {
                    n
                } else {
                    x
                }
            }
            (x, n) => x.or(n).unwrap_or(Accuracy::ZERO),
        });
        let res = body.resolution();
        // The coincidence reach the boolean reads (PF1179, one rule kernel-wide): the tolerance
        // and the rounding of the copies past it, at the largest coordinate the body reaches, so
        // the check never reads as a crossing what the boolean decided is one place.
        let size = body.bounding_box().map_or(0.0, |e| {
            [e.min(), e.max()]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .fold(0.0, |m: f64, x| m.max(x.abs()))
        });
        let allowed = coincidence_reach_3d(res, accs[0], accs[1], size).mm();
        out.asked.allowed = allowed;
        let far = Extent::known(body.bounding_box().map_or([0.0; 3], |e| {
            let (p, q) = (e.min(), e.max());
            [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| a.abs().max(b.abs()))
        }));
        let (Some(ea), Some(eb), Some(ba), Some(bb)) = (
            pair_box(a, b, budget, stop)?,
            pair_box(b, a, budget, stop)?,
            bounds_a,
            bounds_b,
        ) else {
            out.undecided
                .push(left_open([ia, ib], allowed, Why::Enclosure));
            return Err(Ended::Answered);
        };
        Ok(Self {
            body,
            a,
            b,
            ia,
            ib,
            bounds: [ba, bb],
            rims: [rim_a, rim_b],
            boxes: [box_a, box_b],
            near,
            accs,
            accs_mm: accs.map(|acc| acc.length().mm()),
            res,
            zone: res.zone().mm(),
            size,
            allowed,
            far,
            ea,
            eb,
            corners: OnceCell::new(),
        })
    }

    /// Each face and its rim's records.
    pub(super) fn rimmed(&self) -> [(Face<'b>, &Rim); 2] {
        [(self.a, &*self.rims[0]), (self.b, &*self.rims[1])]
    }

    /// The vertices the two faces share ([`corners_in`]).
    pub(super) fn corners(&self) -> &[Corner] {
        self.corners
            .get_or_init(|| corners_in(self.body, self.rimmed()))
    }

    /// Each face's boundary edges, as a list.
    pub(super) fn edges(&self) -> [&[Bound<'b>]; 2] {
        self.bounds.each_ref().map(|b| &***b)
    }

    /// Each face and its whole box, for the proofs of the whole pair among the asks of its pieces.
    pub(super) const fn whole(&self) -> [(Face<'b>, Extent2d); 2] {
        [(self.a, self.ea), (self.b, self.eb)]
    }

    /// What stands the resolution apart is two places, though the reach holds the rounding past it
    /// (module doc, "Exactly the resolution").
    pub(super) fn limit(&self) -> Limit<'_> {
        let (res, accs) = (self.res, self.accs);
        Limit::new(coincident(res, accs[0], accs[1]).mm(), res, &self.far)
    }

    /// The pair left open for `why`, nothing known of how deep the faces cross.
    pub(super) fn open(&self, why: Why) -> Undecided {
        left_open([self.ia, self.ib], self.allowed, why)
    }

    /// Ends the pair on a halt outside the search ([`halt`]).
    pub(super) fn halt<T>(&self, h: Halt, out: &mut Found) -> Result<T, Ended> {
        halt(h, |why| self.open(why), out)?;
        Err(Ended::Answered)
    }
}

fn left_open([ia, ib]: [FaceId; 2], allowed: f64, why: Why) -> Undecided {
    Undecided::FacesCross {
        a: ia,
        b: ib,
        depth: whole(),
        allowed: Length::from_mm(allowed),
        why,
    }
}

/// What is asked of a pair besides whether it crosses, and how.
#[derive(Clone, Copy)]
pub(super) struct Question {
    /// Whether the shells of the two are asked to touch.
    pub(super) check_contact: bool,
    /// Separate trimmed panels may be charts of the very same spline.
    /// In that case the ordinary coincident-surface classifier
    /// already intersects the parameter boxes on every periodic lift.
    /// Avoid speculative separation tests derived for different nets.
    /// Still ask all edge, shell, fold and overlap questions.
    pub(super) same_net: bool,
}

impl Question {
    /// What `touch` asks of a pair with these `joints`.
    pub(super) fn of(meeting: &Meeting<'_>, joints: &Joints, touch: Touching) -> Self {
        let &Meeting { a, b, .. } = meeting;
        let check_contact = joints.shared.is_empty()
            && match touch {
                Touching::Unasked => false,
                Touching::ShellsApart => apart_shells(a, b),
                Touching::Any => true,
            };
        let same_net = !check_contact
            && matches!(a.surface(), Surface::Nurbs(_))
            && a.surface() == b.surface();
        Self {
            check_contact,
            same_net,
        }
    }

    /// Faces of shells apart that share no vertex: whether they touch is their distance
    /// (module doc, shells touching).
    pub(super) fn by_distance(self, meeting: &Meeting<'_>) -> bool {
        self.check_contact && meeting.corners().is_empty()
    }
}
