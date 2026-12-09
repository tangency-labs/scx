A recognised surface's normal side, proved piece by piece against the given surface's
(`scx_surface::recognize::agree::opposed`, row PF2065): a knot span no wider than
`f64::EPSILON` times its parameter range (a face's box rounded outward past a net's end, a
sliver span of width 7.8e-303 in `iso_line::a_flat_revolution...`) is not read when a wider
span exists on that axis, because its enclosures are not finite. The span is a line of the
parameter plane in effect, but that is not proved. There is no pin method: the recognizer
is scx's own (SU7). Owed: an enclosure of the given normal over a sub-eps span (or a proof
that the net's normal on it is the limit from the adjacent wide span), so the span is read
rather than skipped.
