// Written for solidcorex. Apache-2.0.
//! How far what was built may be from what a file states ([`Limits`]), by the kind of value.

/// How far each kind of value may be from the file's for [`compare`](super::compare) to say that
/// it matches. The defaults are the practice's: its examples from industry (CAx-IF, geometric and
/// assembly validation properties 4.6, section 4.13.3), and for tessellated shapes the end of
/// its yellow band. A caller changes them field by field:
///
/// ```
/// use scx_step::validation::Limits;
/// let mut limits = Limits::default();
/// limits.volume = 1e-3;
/// ```
///
/// A limit that is not a number, or is below 0, matches nothing.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Limits {
    /// Of a volume, as a fraction of the file's: 0.005 (0.5 %).
    pub volume: f64,
    /// Of an area, as a fraction of the file's: 0.005 (0.5 %).
    pub area: f64,
    /// Of a length, as a fraction of the file's: 0.005 (0.5 %).
    pub length: f64,
    /// Of a centre, by the size of what it is the centre of: 0.02 mm and 0.001 (0.1 %) of it. That
    /// of what an assembly or a mapped item places may be further off where one placement's axes, turned
    /// by no more than the digits they are written with hide, put it where it is stated, and is not
    /// compared where these leave that open
    /// ([`Why::FewDigits`](super::Why::FewDigits)).
    pub centre: Near,
    /// Of a corner of a bounding box, by the box's space diagonal: 0.005 (0.5 %) of it, and
    /// 0.0001 mm for the digits a file writes and for the zone (0.00001 mm by default) that the
    /// certified box of a body is wider by on each side. That zone is more than 0.5 % of a part of
    /// a few thousandths of a millimetre. A box over it by no more than the digits of the mapped items
    /// allow that place its bodies is not compared ([`Why::FewDigits`](super::Why::FewDigits)).
    pub corner: Near,
    /// Of a notional solids centroid, by its distance from the assembly's origin: 0.0001 mm, and
    /// a millionth of it for the digits a file writes. Where the rounding of the
    /// reader's own places and of their sum could decide, nothing is said
    /// ([`Why::Uncertain`](super::Why::Uncertain)).
    pub notional: Near,
    /// Of the area or the length of tessellated shapes, as a fraction of the file's: 0.001
    /// (0.1 %), from where the practice (3D tessellated geometry 1.1, section 8.6) has a result
    /// red. Such a value is a plain sum over the same triangles, so what differs is the digits
    /// written.
    pub mesh: f64,
    /// Of a centre of tessellated shapes or a corner of their box, by the diagonal of their box:
    /// 0.0001 mm and 0.001 (0.1 %) of it.
    pub mesh_point: Near,
}

/// How far a point may be from the file's: a distance, and a fraction of a size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Near {
    /// The distance (mm).
    pub distance: f64,
    /// The fraction of the size, which is added to it.
    pub of_size: f64,
}

impl Near {
    /// Within `distance` (mm) and `of_size` of the size.
    #[must_use]
    pub const fn new(distance: f64, of_size: f64) -> Self {
        Self { distance, of_size }
    }

    /// How far apart two points of something of this `size` may be (mm); no number, which nothing
    /// is within, when one of the two is none or below 0. `None` for a size past what a number
    /// holds, which gives no limit.
    pub(crate) fn of(self, size: f64) -> Option<f64> {
        if !size.is_finite() {
            return None;
        }
        Some(if self.distance >= 0.0 && self.of_size >= 0.0 {
            self.distance + self.of_size * size
        } else {
            f64::NAN
        })
    }
}

impl Default for Limits {
    fn default() -> Self {
        Self::PRACTICE
    }
}

impl Limits {
    /// The practice's, which are the default.
    pub const PRACTICE: Self = Self {
        volume: 5e-3,
        area: 5e-3,
        length: 5e-3,
        centre: Near::new(0.02, 1e-3),
        corner: Near::new(1e-4, 5e-3),
        notional: Near::new(1e-4, 1e-6),
        mesh: 1e-3,
        mesh_point: Near::new(1e-4, 1e-3),
    };

    /// One fraction for all ([`check`](super::check)'s).
    pub(super) const fn all(fraction: f64) -> Self {
        let near = Near::new(0.0, fraction);
        Self {
            volume: fraction,
            area: fraction,
            length: fraction,
            centre: near,
            corner: near,
            notional: near,
            mesh: fraction,
            mesh_point: near,
        }
    }
}
