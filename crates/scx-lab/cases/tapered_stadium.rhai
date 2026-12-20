// Written for solidcorex. Apache-2.0.
// A tapered stadium with a tapered round boss at each end (PF5979, Brett's pick T, 12-20).
//
// The design: two circles of radius 10 at 30 mm centres joined by their tangent lines. The
// stadium (the sketch's middle region and both discs, merged) is extruded 10 high, and each
// disc `10 + rise` high, all with the same inward draft (SolidCraft's taper -5 deg); the
// bosses are joined to the stadium. Each boss is a frustum on the stadium's end circle with
// the stadium's draft, so the stadium's flat side walls are tangent to both cones along a
// line, and its round ends lie on the cones.
//
// Expected (Brett): no sliver face. Each flat side wall is one plane meeting the cone flanks
// tangentially, the stadium's top meets each cone in one arc. With no blend the body has
//   rise 0:  bottom, top, two side walls, two cone ends: 6 faces;
//   rise>0:  bottom, top, two side walls, two cones, two cone tops: 8 faces;
// that is the gate below (`expect faces`), so the lab flags any sliver or split.
//
//   rise    how far the bosses continue past the stadium's top: 0 flush (the reduced repro),
//           10 the design's value, larger.
//   offset  the right-hand line's start off the exact tangent point of circle a, along the
//           line, the point snapped on the circle (the design has 7.46e-5): 0 / 1e-6 / 1e-5 /
//           7.46e-5 / 1e-3. scx refuses the taper from 1e-4 (PF5937, PF5640).
//   cones   `through`: the bosses extruded from the base, as in the design, and the stadium
//           joined to them; `above`: the bosses' frustums from the stadium's top up only (the
//           same solid).
//   construction  `merged`: the stadium is one profile (the sketch's middle region and both
//           discs merged before the taper), what SolidCraft's Extrude2 builds; `pieces`
//           (PF5990): the three profiles Extrude2 names each tapered on its own and joined:
//           the waist (the middle region, bounded by both circles from outside, so its arc
//           walls lean away from the cones) and both discs 10 high.
//   fillet1 none / on: the design's Fillet1, r 3 on the right-hand (y = -R) side wall's top
//           edge (`meeting` the wall's plane and the top's), on the unblended body.
//   split   none / cones: each boss's cone cut in two along its generators at +-90 deg from the
//           top's level up (`imprint` of a block over the middle), the input SolidCraft's
//           Fillet1 meets: its join keeps the cone's Extrude1 piece (the inner half above the
//           top) apart from the rest, so the fillet's end vertex has a smooth split edge
//           running up the cone (PF5990). The same solid, 10 faces (both kernels' imprints
//           also cut each piece at the cone's seam, and the pin each cap: scx 12, pin 14).
//   blend   none / round / chamfer of the stadium top's outline (`in_plane`): the side
//           walls' top edges and the arcs where the top meets the bosses, round each boss and
//           back out; `size` the radius or distance. (Chosen by plane: by origin (`between`)
//           the merged boss/end-wall cone carries both shapes, so the smooth side-wall/cone
//           edges would be taken too.)
//
// Closed forms (no blend, offset 0; t = tan(draft), R = 10, L = 30, h = 10):
//   stadium  V = pi h/3 (R^2 + R r + r^2) + 2 L h (R + r)/2,  r = R - h t
//   boss     V = pi rise/3 (r^2 + r s + s^2),                 s = r - rise t
// The union is the stadium and the two boss parts above its top.

describe("tapered_stadium", "Tapered stadium with tapered round bosses rising past it; side walls tangent to the cones (no sliver), tangent offset, top-to-boss blend");

let rise   = param("rise", 10.0, #{ min: 0.0, max: 30.0, unit: "mm" });
let offset = param("offset", 0.0, #{ min: 0.0, max: 0.001, unit: "mm" });
let draft  = param("draft", 5.0, #{ min: 0.0, max: 15.0, unit: "deg" });
let cones  = choice("cones", "through", ["through", "above"]);
let blend  = choice("blend", "none", ["none", "round", "chamfer"]);
let size   = param("size", 1.0, #{ min: 0.1, max: 3.0, unit: "mm" });
let construction = choice("construction", "merged", ["merged", "pieces"]);
let fillet1 = choice("fillet1", "none", ["none", "on"]);
let split = choice("split", "none", ["none", "cones"]);

const R = 10.0;
const L = 30.0;
const H = 10.0;

if cones == "above" && rise <= 0.0 {
    throw "cones = above needs rise > 0";
}
if fillet1 == "on" && blend != "none" {
    throw "fillet1 and blend are separate designs: set one";
}

let up = [0.0, 0.0, 1.0];
let base = frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]);
let stadium = if construction == "merged" {
    tapered(base, stadium([0.0, 0.0], [L, 0.0], R, offset), H, draft)
} else {
    let w = tapered(base, waist([0.0, 0.0], [L, 0.0], R, offset), H, draft);
    let a = tapered(base, disc([0.0, 0.0], R), H, draft);
    let b = tapered(base, disc([L, 0.0], R), H, draft);
    union(union(w, a), b)
};

let body = if rise == 0.0 || cones == "through" {
    let a = tapered(base, disc([0.0, 0.0], R), H + rise, draft);
    let b = tapered(base, disc([L, 0.0], R), H + rise, draft);
    union(union(a, b), stadium)
} else {
    // the boss frustums from the stadium's top, their base the stadium's end circle there
    let r = R - H * tan(draft * pi() / 180.0);
    let top = frame([0.0, 0.0, H], up, [1.0, 0.0, 0.0]);
    let a = tapered(top, disc([0.0, 0.0], r), rise, draft);
    let b = tapered(top, disc([L, 0.0], r), rise, draft);
    union(stadium, union(a, b))
};
// No sliver: the gate on the unblended body.
expect(body, #{ check: "clean", faces: if rise == 0.0 { 6 } else { 8 } });
show(body);

if split == "cones" {
    if rise <= 0.0 || cones != "through" {
        throw "split = cones needs rise > 0 and cones through";
    }
    // a block over the middle from the top's level up: its x = 0 and x = L faces cut each
    // cone along its generators at +-90 deg (below the top those are the walls' tangent
    // edges already); its bottom lies on the top face, its top on the bosses' caps (both
    // plane on plane, cutting nothing) and its other faces miss the body
    let cut = box(frame([0.0, -2.0 * R, H], up, [1.0, 0.0, 0.0]), L, 4.0 * R, rise);
    body = imprint(body, cut);
    expect(body, #{ check: "clean" });
    show(body);
}

if fillet1 == "on" {
    // the y = -R wall: through (L, -R, 0), leaning in by the draft
    let t = tan(draft * pi() / 180.0);
    let edge = meeting(body, [L, -R, 0.0], [0.0, -1.0, t], [0.0, 0.0, H], up);
    let out = round(body, edge, 3.0);
    expect(out, #{ check: "clean" });
    show(out);
}

if blend != "none" {
    // the stadium top's outline: the side walls' top edges (convex) and, with rise > 0,
    // the arcs where the top meets the bosses (concave), round each boss and back out
    let edges = in_plane(stadium, [0.0, 0.0, H], up);
    let out = if blend == "round" { round(body, edges, size) } else { chamfer(body, edges, size) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{
    rise: [10.0, 20.0],
    offset: [0.0, 0.000001, 0.00001, 0.00007461253125413648, 0.001],
    cones: ["through", "above"],
});

gate(#{ rise: 10.0 });
gate(#{ rise: 0.0 });
gate(#{ rise: 10.0, offset: 0.00007461253125413648 });
gate(#{ rise: 10.0, blend: "round", size: 1.0 });
gate(#{ rise: 10.0, blend: "chamfer", size: 1.0 });
gate(#{ rise: 0.0, blend: "round", size: 1.0 });
gate(#{ rise: 10.0, offset: 0.00007461253125413648, fillet1: "on" });
gate(#{ rise: 10.0, offset: 0.00007461253125413648, construction: "pieces" });
gate(#{ rise: 10.0, split: "cones", fillet1: "on" });
