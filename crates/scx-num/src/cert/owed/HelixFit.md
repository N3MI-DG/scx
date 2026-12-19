A helix (or a conical helix) made as a cubic B-spline by `scx_curve::helix::helix` (row
PF5832, the pin's `create_helix` of #33821): the spiral is interpolated at equal angles with
its exact end tangents (the pin's `approx_spiral` and `create_helix_segment`), and its
deviation from the exact helix is checked by sampling, at
`max(1024, min(20000, 200 turns + 16)) + 1` parameters, each curve point paired with the helix
point at the same height. Owed: a certified bound of the fit's distance from the exact helix
over every span. scx's certified fit (`scx_nurbs::fit::fit_within`) cannot make it: it stops
at 4096 control points, and a helix of 124 turns needs about 7000 spans.
