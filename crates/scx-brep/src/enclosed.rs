// Written for solidcorex. Apache-2.0.
//! The space a closed sheet encloses ([`Brep::enclosed_region`]).

use crate::brep::Brep;
use crate::id::RegionId;

impl Brep {
    /// The region a closed sheet in one piece encloses: every face lies between one shell of the
    /// outside and one shell of another empty region, as the faces of a solid with its material taken
    /// out do. `None` for any other body: at once for a solid's one region of material, and most
    /// others at their first face. [`Draft::turn_over`](crate::Draft::turn_over) asks the same before
    /// it says that thickening `Out` stays outside: the two change together.
    ///
    /// `charge` is asked for 1 before each slot of the face table and then of the shell table is
    /// read, an empty one too, and for each empty slot of the region table before the inside's.
    /// Only the records are read: no index of the body is built.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn enclosed_region<E>(
        &self,
        mut charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<RegionId>, E> {
        let t = self.tables();
        let two = t.regions.live() == 2;
        if two {
            // (slot 0 is the outside's)
            for slot in 1..t.regions.slots() {
                match t.regions.at(slot) {
                    Some((_, r)) if r.solid => return Ok(None),
                    Some(_) => break,
                    None => charge(1)?,
                }
            }
        }
        let mut one = None;
        for slot in 0..t.faces.slots() {
            charge(1)?;
            let Some((_, f)) = t.faces.at(slot) else {
                continue;
            };
            let sides = f.sides.map(|s| (s, t.shells.get(s).map(|r| r.region)));
            let [(front, Some(a)), (back, Some(b))] = sides else {
                return Ok(None);
            };
            let sides = match [a, b].map(|r| r == RegionId::OUTSIDE) {
                [true, false] => (front, back, b),
                [false, true] => (back, front, a),
                _ => return Ok(None),
            };
            if *one.get_or_insert(sides) != sides {
                return Ok(None);
            }
        }
        let Some((_, within, region)) = one.filter(|_| two) else {
            return Ok(None);
        };
        // (the region has no other shell: a sheet within this one would be left out of the solid)
        for slot in 0..t.shells.slots() {
            charge(1)?;
            if (t.shells.at(slot)).is_some_and(|(s, r)| r.region == region && s != within) {
                return Ok(None);
            }
        }
        Ok(Some(region))
    }
}
