// Written for solidcorex. Apache-2.0.
// A box standing out of the top of a sphere, united with it, and the whole junction loop
// (the edges between faces from the sphere and faces from the box) filleted.
//
// The point is the sphere's seam meeting a blend, which has caused bugs before. The sphere's
// poles lie on its frame's z axis and its seam is the meridian through its frame's x axis
// (+x here). `cross` chooses where the seam meets the junction loop, as explicit positions:
//   face_mid          poles vertical (the top pole inside the box), the box square to x: the
//                     seam crosses the middle of the box's +x face;
//   face_near_corner  as face_mid, the box turned so the seam crosses its +x face 90% of the
//                     way from the middle to a corner;
//   corner            the box turned so the seam runs exactly through a vertical corner edge;
//   clear             poles horizontal (on y): the seam lies in the plane z = 0, below the
//                     junction loop at every size allowed, and no pole is near the box.
//
// The sphere is centred on the origin, radius 10. The box is centred on the vertical axis:
// `w` along its own x, `d` along its own y, its top `rise` above the sphere's top, its bottom
// `sink` below the lowest point of the junction (the sphere's height under the box's corners),
// so the bottom face lies wholly inside the sphere.

describe("sphere_box_fillet", "Box standing out of a sphere's top, united, junction loop filleted; the sphere's seam crossing the loop at chosen places");

let w      = param("w", 6.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let d      = param("d", 4.0, #{ min: 1.0, max: 18.0, unit: "mm" });
let rise   = param("rise", 3.0, #{ min: 0.2, max: 8.0, unit: "mm" });
let sink   = param("sink", 1.0, #{ min: 0.2, max: 5.0, unit: "mm" });
let cross  = choice("cross", "face_mid", ["face_mid", "face_near_corner", "corner", "clear"]);
let blend  = choice("blend", "round", ["none", "round"]);
let fillet = param("fillet", 1.0, #{ min: 0.1, max: 3.0, unit: "mm" });

const R = 10.0;
const DEG = 57.29577951308232; // degrees per radian

// The box's corners must stay well inside the sphere's outline seen from above.
let hd = sqrt(w * w + d * d) / 2.0;
if hd > 0.95 * R {
    throw `the box's half-diagonal ${hd} reaches past 0.95 of the sphere's radius`;
}

// The turn of the box about the vertical axis, so that the seam (+x) meets the loop where
// `cross` says.
let turn = if cross == "face_near_corner" {
    -atan2(0.9 * d, w) * DEG
} else if cross == "corner" {
    -atan2(d, w) * DEG
} else {
    0.0
};

let s = if cross == "clear" {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), R)
} else {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R)
};

let c = cos_deg(turn);
let sn = sin_deg(turn);
let bottom = sqrt(R * R - hd * hd) - sink;
let top = R + rise;
// The box's corner at its own (-w/2, -d/2), turned.
let ox = -0.5 * w * c + 0.5 * d * sn;
let oy = -0.5 * w * sn - 0.5 * d * c;
let b = box(frame([ox, oy, bottom], [0.0, 0.0, 1.0], [c, sn, 0.0]), w, d, top - bottom);

let body = union(s, b);
expect(body, #{ check: "clean" });
show(body);

if blend == "round" {
    let out = round(body, between(s, b), fillet);
    expect(out, #{ check: "clean" });
    show(out);
}

// Square and oblong boxes, barely out and well clear, every seam crossing.
sweep("grid", #{
    w: [2.0, 8.0, 14.0],
    d: [2.0, 8.0],
    rise: [0.5, 4.0],
    cross: ["face_mid", "face_near_corner", "corner", "clear"],
    fillet: [0.5, 1.5],
});

// Oblong boxes nearly the sphere's width.
sweep("wide", #{
    w: [18.0],
    d: [1.0, 3.0],
    rise: [0.5, 4.0],
    cross: ["face_mid", "face_near_corner", "corner", "clear"],
    fillet: [0.5],
});

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ cross: "face_mid", blend: "none" });
gate(#{ cross: "face_mid" });
gate(#{ cross: "face_near_corner" });
gate(#{ cross: "corner" });
gate(#{ cross: "clear" });
gate(#{ w: 4.0, d: 4.0, cross: "corner", fillet: 0.5 });
