// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick C (12-19, row PF5977; row PF5933). Uses face(shape, name) for a notch's
// own edges and one blend over several joints.
//
// A tower (-5..5)^2 x 0..H with two wings, x 5..5+L (y -5..5) and y 5..5+L (x -5..5), height h. At
// the vertex (5, 5, h) six edges meet: three concave (tower/wing, tower/wing, wing/wing) and three
// convex (the tower's upright edge above h, each wing's top edge beside the other wing). Built as a
// block less three notches, so no two faces are coplanar and every edge has a named origin:
//   n1 = the empty quadrant x > 5, y > 5 (all heights); n2 = above wing x (x > 5, y < 5, z > h);
//   n3 = above wing y (x < 5, y > 5, z > h).
// Concave edges are each notch's own edge: n1's -x/-y, n2's -x/-z, n3's -y/-z.
// Convex edges are between two notches: n2/n3 (tower upright), n1/n2 (wing x's top), n1/n3.
// Expected (closed form): with H = 2h and L = 10 the solid near the vertex is the point-reflection of
// its complement, so rounding all six with one radius adds as much as it removes: V = 4000 mm3
// exactly for every r < 5 (the pin builds 4000.000000, 24 faces). concave alone and convex alone
// differ from 4000 by the same amount with opposite signs (scx: +-6.213970 at r 1). Otherwise
// (h != H/2) the pin as reference.

// The default is a point scx builds (the viewer draws each published case at its defaults); the
// design point is gated beside it.
describe("six_edge_vertex", "Tower with two wings: three concave and three convex edges meet at one vertex; round some or all of them");

let h     = param("h", 10.0, #{ min: 5.0, max: 15.0, unit: "mm" });
let H     = param("H", 20.0, #{ min: 16.0, max: 30.0, unit: "mm" });
let r     = param("r", 3.0, #{ min: 0.25, max: 4.9, unit: "mm" });
let edges = choice("edges", "concave", ["none", "concave", "convex", "all"]);
let blend = choice("blend", "round", ["round", "chamfer"]);

const E = 1.0;   // how far the notches reach past the block
let block = box(frame([-5.0, -5.0, 0.0], [0.0, 0.0, 1.0]), 20.0, 20.0, H);
let n1 = box(frame([5.0, 5.0, -E], [0.0, 0.0, 1.0]), 10.0 + E, 10.0 + E, H + 2.0 * E);
let n2 = box(frame([5.0, -5.0 - E, h], [0.0, 0.0, 1.0]), 10.0 + E, 10.0 + E, H - h + E);
let n3 = box(frame([-5.0 - E, 5.0, h], [0.0, 0.0, 1.0]), 10.0 + E, 10.0 + E, H - h + E);
let body = subtract(subtract(subtract(block, n1), n2), n3);
expect(body, #{ check: "clean", faces: 12 });
show(body);

if edges != "none" {
    let concave = [between(face(n1, "-x"), face(n1, "-y")),
                   between(face(n2, "-x"), face(n2, "-z")),
                   between(face(n3, "-y"), face(n3, "-z"))];
    let convex  = [between(n2, n3), between(n1, n2), between(n1, n3)];
    let js = if edges == "concave" { concave } else if edges == "convex" { convex } else { concave + convex };
    let out = if blend == "round" { round(body, js, r) } else { chamfer(body, js, r) };
    expect(out, #{ check: "clean", faces: 24 });
    show(out);
}

sweep("grid", #{ r: [1.0, 3.0, 4.9], edges: ["concave", "convex", "all"], blend: ["round", "chamfer"] });
sweep("lopsided", #{ h: [7.0, 15.0], r: [1.0, 3.0], edges: ["all"] });

gate(#{ edges: "none" });
gate(#{ edges: "all" });
gate(#{ });
gate(#{ edges: "convex" });
gate(#{ blend: "chamfer", r: 1.0, edges: "all" });
gate(#{ h: 15.0, edges: "all" });
