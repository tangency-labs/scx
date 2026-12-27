// Written for solidcorex. Apache-2.0.
//! Whether a datum target is where the document has it once it is a frame and sizes.
//!
//! A record's target has the middle of its shape, two directions and its extents. The document
//! has the ends of a line and a corner of a rectangle. A frame is square and its place is one of
//! doubles, so what is made of the numbers written is held against them, each end and corner by
//! its difference: to the accuracy a document's bodies are built with, however large the shape is.

use scx_num::frame::Frame;
use scx_num::interval::Ivl;

use super::agree::{Fit, I3, Off, between, cross, judge, moved, size, unit_known};
use super::document::V3;
use super::model::ACCURACY;

/// How the points `there` of the frame `at` are where they are written: each is so far along
/// `at`'s x and y, and written as a place so far from `base`.
fn held(at: &Frame, base: V3, there: &[([f64; 2], I3)]) -> Fit {
    let (o, x, z) = (at.origin(), at.x(), at.z());
    let (x, z) = (unit_known([x.x, x.y, x.z]), unit_known([z.x, z.y, z.z]));
    let y = cross(z, x);
    let from = between([o.x, o.y, o.z], base);
    let each = there.iter().map(|([u, v], written)| {
        let own = moved(moved(from, x, Ivl::from(*u)), y, Ivl::from(*v));
        judge(
            Off::sure(size(moved(own, *written, Ivl::from(-1.0)))),
            ACCURACY,
        )
    });
    each.max().unwrap_or(Fit::Same)
}

/// Of the line from `a` to `b` as one of this `length` about the middle of `at`.
pub(super) fn line(at: &Frame, [a, b]: [V3; 2], length: f64) -> Fit {
    let ends = [
        ([-0.5 * length, 0.0], [Ivl::from(0.0); 3]),
        ([0.5 * length, 0.0], between(b, a)),
    ];
    held(at, a, &ends)
}

/// Of the rectangle that goes `length` along `x` and `width` along `y` from `corner`.
pub(super) fn rectangle(at: &Frame, corner: V3, [x, y]: [V3; 2], [length, width]: [f64; 2]) -> Fit {
    let corners = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]].map(|[i, k]| {
        let along = moved([Ivl::from(0.0); 3], unit_known(x), Ivl::from(i * length));
        let written = moved(along, unit_known(y), Ivl::from(k * width));
        ([(i - 0.5) * length, (k - 0.5) * width], written)
    });
    held(at, corner, &corners)
}

/// Of the circle, or the point where `radius` is 0, about `centre` across `normal`.
pub(super) fn round(at: &Frame, centre: V3, normal: V3, radius: f64) -> Fit {
    let z = at.z();
    let turn = Off::turn(normal, [z.x, z.y, z.z], 0.0) * radius;
    held(at, centre, &[([0.0; 2], [Ivl::from(0.0); 3])]).max(judge(turn, ACCURACY))
}
