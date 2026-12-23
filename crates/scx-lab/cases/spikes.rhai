// Written for solidcorex. Apache-2.0.
// Spikes: spindles crossing at their middles, united, then the edges between them blended in one
// blend. From a SolidCraft design (one sketch, a revolve and two copies turned about its middle);
// the defaults are that design.
//
// One spindle is a circular arc turned about its own chord: a spike each way from the middle,
// a chord from tip to tip, an apothem from the chord's middle out to the arc (the spindle's radius
// there). One revolved face, a pole at each tip, its seam where the sketch lies.
//
// The first spindle stands on z. chord_z and apothem_z size it and the copies z1 and z2 count;
// chord_x, apothem_x and chord_y, apothem_y those x and y count (the design has one size).
// seam_z, seam_x and seam_y turn the same spindles about their own chords, degrees: the solid stays,
// the seams move. At 0 the seam is the design's: towards x on the z spindle, carried along by each
// copy's turn (the x spindle's towards -z, the y spindle's towards x). Each count turns copies of it from z in one upright plane:
// `n` of them at k 180 / n degrees, k = 0 .. n - 1 (k = 0 is the one on z), so they share the
// half turn evenly and make 2 n spikes round the plane:
//   x   towards x (turned about y);
//   y   towards y (turned about x);
//   z1  towards the xy diagonal (1, 1, 0);
//   z2  towards the other one, (1, -1, 0).
// A spindle where one already stands is skipped: the four planes share the z line alone, so that is
// every direction's k = 0 after the first. x = y = 2, z1 = z2 = 1 is three spindles, on z, x and y:
// 6 spikes.
//
// Edges: two spindles are convex and cross along concave edges only, so the blend takes every
// concave edge. With one spindle (all the counts 0 or 1) there is none (`lab_no_edges`).
//
// Truth: one spindle, R = (h^2 + a^2) / (2 a), h = chord / 2, a = apothem, d = R - a, is
// 2 pi (R^2 h - h^3 / 3 - d (h d + R^2 asin(h / R)) + d^2 h) (1705.131224 at the defaults). The
// union is star-shaped about the middle: the integral over directions of (the farthest spindle's
// reach)^3 / 3 (tests/spikes.rs). Blended: no closed form derived. A spindle small enough lies wholly
// inside a larger one and makes no spike.
//
// Known (scx, 12-23): with every spindle in one plane and equal (y = 1, z1 and z2 at most 1), two
// or more touch at the two points of the middle square to that plane, where the edges between them
// cross. The union builds (4 faces for two), and its volume, area and Feature check come back in
// milliseconds; the Full check of it is clean but very slow (two spindles: 101 s, the design 8 s),
// wherever the seams are.
// Unequal sizes, or a spindle over those points (the design's y), do not meet this.

describe("spikes", "Spikes: arcs revolved about their chords, crossing at the middle and united; the edges between them rounded or chamfered");

let chord_x   = param("chord_x", 40.0, #{ min: 10.0, max: 100.0, unit: "mm" });
let apothem_x = param("apothem_x", 5.0, #{ min: 1.0, max: 20.0, unit: "mm" });
let chord_y   = param("chord_y", 40.0, #{ min: 10.0, max: 100.0, unit: "mm" });
let apothem_y = param("apothem_y", 5.0, #{ min: 1.0, max: 20.0, unit: "mm" });
let chord_z   = param("chord_z", 40.0, #{ min: 10.0, max: 100.0, unit: "mm" });
let apothem_z = param("apothem_z", 5.0, #{ min: 1.0, max: 20.0, unit: "mm" });
let seam_x    = param("seam_x", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let seam_y    = param("seam_y", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let seam_z    = param("seam_z", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let x         = param("x", 2.0, #{ min: 1.0, max: 12.0, whole: true });
let y         = param("y", 2.0, #{ min: 1.0, max: 12.0, whole: true });
let z1        = param("z1", 1.0, #{ min: 0.0, max: 12.0, whole: true });
let z2        = param("z2", 1.0, #{ min: 0.0, max: 12.0, whole: true });
let blend     = choice("blend", "none", ["none", "round", "chamfer"]);
let size      = param("size", 1.0, #{ min: 0.1, max: 5.0, unit: "mm" });

// the sketch's region: the chord on the frame's y axis, the arc's middle on its x axis
fn half(chord, apothem) {
    let h = chord / 2.0;
    if apothem >= h {
        throw `the apothem ${apothem} is half the chord ${chord} or more: a ball, not a spike`;
    }
    arc_polygon([[0.0, -h], [0.0, h]], [apothem, 0.0])
}

// v turned by `deg` degrees about the unit axis u
fn turned(v, u, deg) {
    let c = cos_deg(deg);
    let s = sin_deg(deg);
    let k = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) * (1.0 - c);
    [
        v[0] * c + (u[1] * v[2] - u[2] * v[1]) * s + u[0] * k,
        v[1] * c + (u[2] * v[0] - u[0] * v[2]) * s + u[1] * k,
        v[2] * c + (u[0] * v[1] - u[1] * v[0]) * s + u[2] * k,
    ]
}

// a spindle's frame: the sketch's plane, its x axis x (the seam's side) and its normal -y, turned by
// `seam` about z, the chord, then with the copy by `deg` about `u`; the frame's y axis is the chord
fn stand(seam, u, deg) {
    let z = [0.0, 0.0, 1.0];
    frame([0.0, 0.0, 0.0],
        turned(turned([0.0, -1.0, 0.0], z, seam), u, deg),
        turned(turned([1.0, 0.0, 0.0], z, seam), u, deg))
}

let half_x = half(chord_x, apothem_x);
let half_y = half(chord_y, apothem_y);
let half_z = half(chord_z, apothem_z);
let q = sqrt(0.5);
// each direction: its count, the axis its copies turn about, what they are made of and their seam
let rings = [
    [x, [0.0, 1.0, 0.0], half_x, seam_x],
    [y, [1.0, 0.0, 0.0], half_y, seam_y],
    [z1, [-q, q, 0.0], half_z, seam_z],
    [z2, [q, q, 0.0], half_z, seam_z],
];

// the spindle on z, then the others' axes as they are placed
let axes = [[0.0, 0.0, 1.0]];
let body = revolve(stand(seam_z, [0.0, 0.0, 1.0], 0.0), half_z);
for ring in rings {
    let k = 0.0;
    while k < ring[0] {
        let deg = k * 180.0 / ring[0];
        k += 1.0;
        let a = turned([0.0, 0.0, 1.0], ring[1], deg);
        // the same line, either way along it: different spindles stand 10 degrees apart or more
        let there = false;
        for b in axes {
            let dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            if dot * dot > 1.0 - 1e-9 { there = true; }
        }
        if there { continue; }
        axes.push(a);
        body = union(body, revolve(stand(ring[3], ring[1], deg), ring[2]));
    }
}
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, concave(body), size) } else { chamfer(body, concave(body), size) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("counts", #{ x: [1.0, 2.0, 3.0], y: [1.0, 2.0, 3.0], z1: [0.0, 2.0], z2: [0.0, 2.0] });
sweep("blend", #{ x: [2.0, 3.0], y: [1.0, 2.0], blend: ["round", "chamfer"], size: [0.25, 0.5, 1.0, 2.0] });
sweep("seams", #{ seam_x: [0.0, 45.0, 90.0], seam_y: [0.0, 45.0, 90.0], seam_z: [0.0, 45.0, 90.0], blend: ["none", "round"] });
sweep("shape", #{ chord_x: [20.0, 60.0], apothem_x: [3.0, 8.0], chord_z: [40.0, 80.0], apothem_z: [3.0, 8.0], blend: ["none", "round", "chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ x: 1.0, y: 1.0 });
gate(#{ y: 1.0 });
gate(#{ x: 3.0, y: 3.0 });
gate(#{ z1: 2.0, z2: 2.0 });
gate(#{ chord_x: 60.0, apothem_x: 6.0, chord_y: 30.0, apothem_y: 4.0 });
gate(#{ seam_x: 45.0, seam_y: 45.0, seam_z: 45.0 });
gate(#{ y: 1.0, blend: "round" });
gate(#{ y: 1.0, blend: "chamfer" });
gate(#{ blend: "round" });
gate(#{ blend: "chamfer" });
