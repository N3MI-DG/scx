// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick B (12-19, row PF5977; row PF5932). Uses one blend over several joints
// for the choices "both" and "all".
//
// sphere_box_fillet's geometry with the box's own corner edges rounded too: a sphere (radius 10 at the
// origin) united with a box (w x w, z from `bottom` to `top`, centred on the z axis). The box is made
// of three slabs so its edges can be named by origin: bx gives the +-x faces, by the +-y faces, bz the
// top and bottom. "junction" rounds the loop where the box meets the sphere (sphere_box_fillet), 
// "vertical" the box's 4 upright edges (they end on the sphere), "both" the two together: at each of
// the 4 points where an upright edge meets the sphere, one convex round meets two concave ones (a
// mixed corner of 3 rounds). "all" adds the 4 top edges (the design). The sphere's seam crosses the
// +x face's junction, as in sphere_box_fillet's face_mid.
// Expected: the pin as reference (no closed form): r 3, all: 4682.994158 mm3, 27 faces.

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("sphere_box_corner", "Sphere united with a box; the junction loop and the box's upright edges rounded together (mixed 3-round corners)");

let w      = param("w", 10.0, #{ min: 4.0, max: 14.0, unit: "mm" });
let top    = param("top", 15.0, #{ min: 11.0, max: 20.0, unit: "mm" });
let r      = param("r", 3.0, #{ min: 0.25, max: 4.0, unit: "mm" });
let edges  = choice("edges", "junction", ["junction", "vertical", "both", "all"]);

const R = 10.0;
const L = 40.0;   // the slabs' extent where the box is not bounded
let hw = w / 2.0;
if hw * sqrt(2.0) > 0.95 * R { throw `the box's corners reach past the sphere`; }
let bottom = sqrt(R * R - 2.0 * hw * hw) - 2.0;   // under the junction's lowest point

let s  = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R);
let bx = box(frame([-hw, -L, -L], [0.0, 0.0, 1.0]), w, 2.0 * L, 2.0 * L);
let by = box(frame([-L, -hw, -L], [0.0, 0.0, 1.0]), 2.0 * L, w, 2.0 * L);
let bz = box(frame([-L, -L, bottom], [0.0, 0.0, 1.0]), 2.0 * L, 2.0 * L, top - bottom);
let b  = intersect(intersect(bx, by), bz);
let body = union(s, b);
expect(body, #{ check: "clean" });
show(body);

let out = if edges == "junction" {
    round(body, between(s, b), r)
} else if edges == "vertical" {
    round(body, between(bx, by), r)
} else if edges == "both" {
    round(body, [between(s, b), between(bx, by)], r)
} else {
    round(body, [between(s, b), between(bx, by), between(bz, bx), between(bz, by)], r)
};
expect(out, #{ check: "clean" });
show(out);

sweep("grid", #{ w: [6.0, 10.0, 12.0], r: [1.0, 2.0, 3.0], edges: ["junction", "vertical", "both", "all"] });
sweep("tall", #{ top: [12.0, 20.0], r: [0.5, 2.0], edges: ["both"] });

gate(#{ edges: "vertical" });
gate(#{ });
gate(#{ edges: "both" });
gate(#{ edges: "all" });
gate(#{ w: 6.0, r: 1.0, edges: "both" });
