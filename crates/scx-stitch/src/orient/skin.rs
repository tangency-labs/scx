// Written for solidcorex. Apache-2.0.
//! Whether two sets of faces stand clear of each other (row PF7604). Sheets and solids come to
//! a stitch as separate bodies, so nothing says the faces of one do not cross those of
//! another; only where they are proved not to does the side of one point of a set tell the
//! side of all of it.
//!
//! Two faces are clear by boxes that do not meet, or by a certified lower bound of the
//! distance between them ([`faces_contact`]) past both their records. Faces that touch are not
//! clear, and nor is a pair the search does not settle.

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{BodyqError, ContactError, faces_contact};
use scx_brep::{Brep, Face, FaceId, Finished};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::round_up;
use scx_surface::{Aim, Short};

use super::Unit;

/// The most work one pair of faces is given: a limit, past which the pair is not proved clear.
const PAIR_WORK: u64 = 1 << 16;

/// A face with the room its records ask for.
struct Skin {
    face: FaceId,
    /// How far from the face anything of it may stand.
    stands: f64,
    /// A box that holds all of that.
    bx: Extent3d,
}

impl Skin {
    /// `f`'s; `None` where it cannot be boxed.
    ///
    /// Four of the largest record of the face and its rim: an edge stands off the face by one,
    /// a vertex off its edge's end by two (the edge's and its own), and the vertex reaches its
    /// own record about that.
    fn of(f: Face<'_, Finished>, zone: f64) -> Option<Self> {
        let own = f.rim_accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let stands = 4.0 * own;
        Some(Self {
            face: f.id(),
            stands,
            bx: f.bounding_box()?.expanded(stands)?,
        })
    }
}

/// The skins of a set of faces, and the box about them.
pub(super) struct Skins {
    skins: Vec<Skin>,
    pub(super) bx: Extent3d,
}

impl Skins {
    /// Those of the unit `u` of `body`; the face that cannot be boxed otherwise, or `None` for
    /// a unit of no face.
    pub(super) fn of(body: &Brep, u: &Unit) -> Result<Self, Option<FaceId>> {
        let zone = body.resolution().zone().mm();
        let mut skins = Vec::with_capacity(u.faces.len());
        let mut bx: Option<Extent3d> = None;
        for &(f, _) in &u.faces {
            let skin = body
                .face(f)
                .and_then(|f| Skin::of(f, zone))
                .ok_or(Some(f))?;
            bx = Some(bx.map_or(skin.bx, |b| b.union(skin.bx)));
            skins.push(skin);
        }
        Ok(Self {
            skins,
            bx: bx.ok_or(None)?,
        })
    }

    pub(super) fn tree(&self) -> BoxTree<Extent3d> {
        let boxes: Vec<Extent3d> = self.skins.iter().map(|s| s.bx).collect();
        BoxTree::new(&boxes)
    }

    /// The first face of these not proved clear of every face of `other`, whose
    /// [`Skins::tree`] is `tree`; `None` where all are.
    pub(super) fn not_clear(
        &self,
        other: &Self,
        tree: &BoxTree<Extent3d>,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, BodyqError> {
        for a in &self.skins {
            budget.charge(1)?;
            for b in tree.overlapping(&a.bx, 0.0) {
                let Some(b) = other.skins.get(b) else {
                    return Ok(Some(a.face));
                };
                if !clear(body, a, b, budget, stop)? {
                    return Ok(Some(a.face));
                }
            }
        }
        Ok(None)
    }
}

// perf: one certified distance search a pair of faces whose boxes meet (row PF7604)
fn clear(
    body: &Brep,
    a: &Skin,
    b: &Skin,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let allowed = round_up(a.stands + b.stands);
    let scale = [a.bx, b.bx]
        .iter()
        .flat_map(|b| [b.min(), b.max()])
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    let aim = Aim::near_at(allowed, scale);
    let left = budget.remaining();
    let mut own = Budget::new(left.min(PAIR_WORK));
    let near = faces_contact(body, &[a.face], body, &[b.face], aim, &mut own, stop);
    // what the pair spends comes off the caller's budget
    budget.charge(own.used())?;
    let ran_out = matches!(
        near,
        Err(ContactError::Short {
            why: Short::Exhausted(_),
            ..
        } | ContactError::Query(BodyqError::Exhausted { .. }))
    );
    if ran_out && left < PAIR_WORK {
        // the caller's budget cut it short, not the pair's share: more work may prove it clear
        let limit = budget.limit();
        return Err(BodyqError::Exhausted { limit });
    }
    match near {
        Ok(near) => Ok(near.gap.exceeds(allowed) == Some(true)),
        Err(ContactError::Short { reached, why }) => match why {
            Short::Stopped => Err(BodyqError::Cancelled),
            _ => Ok(reached.gap.exceeds(allowed) == Some(true)),
        },
        Err(ContactError::Query(BodyqError::Cancelled)) => Err(BodyqError::Cancelled),
        // the pair's share ran out, or a face the search cannot read: not proved clear
        Err(ContactError::Query(_)) => Ok(false),
    }
}
