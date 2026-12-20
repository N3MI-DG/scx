// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick M (12-19, row PF5977; row PF5934). Uses the torus and, for both rims,
// one blend over several joints.
//
// A 20 mm cube intersected with a cylinder of radius rc (the cube's upright edges become curved
// faces), then a ring groove cut round its waist by a torus (major 12, minor 5, on the z axis). Each
// rim of the groove is a chain of arcs on the cube's flat faces and on the cylinder, with a corner
// wherever the cube face meets the cylinder: there the rim chamfer's corner is between a plane, a
// cylinder and the torus. scx (gate 1093) refuses the chamfer of a whole rim (blend_corner_solve: "the face of
// the edge is not a net"), the same message as the design; the pin builds it (rc 11, d 1: one rim
// 5598.365149 mm3, 28 faces; both rims 5570.447046, 37 faces). Rounds build on both and agree to
// 1e-8 (r 1: 5620.306795). A single arc on a cube face builds on both but they differ: d 1 scx (gate 1093)
// 5621.646616, pin 5622.228417 (chamfer law; to rule).
// Expected: the pin as reference for the chamfer (no closed form derived).

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("torus_groove_rim", "A torus groove round a rounded-corner block; its rim chamfered or rounded across plane/cylinder corners");

let rc    = param("rc", 11.0, #{ min: 10.2, max: 14.0, unit: "mm" });
let s     = param("s", 1.0, #{ min: 0.25, max: 1.5, unit: "mm" });
let rims  = choice("rims", "both", ["both", "flat_faces"]);
let blend = choice("blend", "round", ["none", "chamfer", "round"]);

let cube = box(frame([-10.0, -10.0, -10.0], [0.0, 0.0, 1.0]), 20.0, 20.0, 20.0);
let cyl  = cylinder(frame([0.0, 0.0, -11.0], [0.0, 0.0, 1.0]), rc, 22.0);
let ring = torus(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 12.0, 5.0);
let body = subtract(intersect(cube, cyl), ring);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    // both: every rim edge (on the flats and on the cylinder); flat_faces: the arcs on the cube's faces only
    let j = if rims == "both" { [between(ring, cube), between(ring, cyl)] } else { between(ring, cube) };
    let out = if blend == "chamfer" { chamfer(body, j, s) } else { round(body, j, s) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ rc: [10.5, 11.0, 11.5, 13.0], s: [0.5, 1.0, 1.5], blend: ["chamfer", "round"] });

gate(#{ blend: "none" });
gate(#{ blend: "chamfer" });
gate(#{ });
gate(#{ rims: "flat_faces", blend: "chamfer" });
