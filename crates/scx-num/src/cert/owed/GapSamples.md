The largest distance between two points of a body that should coincide, measured at a fixed set
of samples (`scx_check::largest_gap`, row PF2093; the pin's `eval::agreement::largest_gap`,
#27520): each edge's curve at its two ends against its vertices, and each use's pcurve lifted
onto its face's surface at the edge's start, middle and end against the edge's curve. The gap
returned is the largest of those samples, so it is a lower bound on the body's true largest gap,
not an upper one: a stray between the samples is not seen. Owed: a certified enclosure of the
largest gap over every edge's whole interval and every use's whole pcurve (interval evaluation
of the curve and the lifted pcurve, branch and bound on the interval of the parameter), so that
the figure is a bound on the body's agreement and not the sampled one's.
