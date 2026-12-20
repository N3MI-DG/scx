// Written for solidcorex. Apache-2.0.
// A block 50 x 50 x 10 built from three boxes, so its top-left edge has its own origin:
// m (the block), t (gives the top face, z = 10) and l (gives the left face, x = 0). A through
// hole of radius 5 about (hx, 25). The top-left edge (between faces from l and faces from t)
// is rounded with radius R: at R 10 the round takes the left face's whole height, and its
// band on the top is x in [0, R], so at hx = R the hole's centre lies on the round's tangent
// line. Then the hole's whole rim (the arcs on the top and on the round, one tangent chain:
// a blend's face keeps the origins of the faces it joins) is chamfered with distance d, or
// rounded: a blend run over an earlier blend.
//
// Where the chamfer eats through the bottom: at the defaults the rim's lowest point is on
// the round at x = hx - 5 = 5, height sqrt(10^2 - 5^2) = sqrt 75 = 8.660 above the bottom, so
// from d = sqrt 75 the chamfer's foot on the hole's wall runs out through the block's
// bottom. On the round's side the rim's lowest point is 30 degrees round the arc, so the
// chamfer's foot there (measured along the round) reaches the round's lower end at
// d = 10 (pi/2 - pi/6) = 10 pi / 3 = 10.472 (PF5366): every d up to there is expected to
// BUILD.
//
// How large d may be (hole-rim-range-1, 12-20). A chamfer's foot runs d along each face's
// section (D59) and the hole's wall is continued below the bottom, so the wall never limits
// it; the chain on the other side does: top, round, left face (10 - R tall) and its end at
// the bottom edge, or the top's edge at the front and back faces. Past the chain's end in
// some section there is no foot, the hole breaks out, and the chamfer is refused. At R 10 the
// left face is gone and the chain at y = 25 ends at the round's lower end, 10 pi / 3 from the
// rim (R 8: 8 (pi/2 - asin(3/8)) + 2 = 11.491; R 6: 6 (pi/2 - asin(1/6)) + 4 = 12.420); the
// longest any section allows is 20, at hx 20 where the top's foot reaches the front edge
// (y = 0) first. A round's ball touches the wall and the chain: at hx = R = 10 its centre at
// y = 25 is (5 - d, sqrt(75 - 30 d)), so no ball fits past d = 2.5, where it touches the round
// at its lower end (0, 25, 0) and the hole breaks out; the ball itself dips below the bottom
// past d = (sqrt(1200) - 30) / 2 = 2.3205. The largest any (R, hx) allows is 11, at R 4,
// hx 20, where the top's contact reaches the round's tangent line with the ball larger than
// the round (no ball of that size rolls on over it).
//
// Expected (closed form, distance along each face): d 8: 21698.958397 mm^3; d 9: 21250.603204;
// d 10: 20749.4388; d 10 pi / 3: 20503.439849 (truths of PF5366, n 40, nr 64). The pin builds d 8 to its own setback law
// (21705.536770) and refuses d 9 and up; scx builds the truths at d 8 and 9 and refuses d 10
// and up (PF5366).

describe("hole_rim_over_round", "A hole's rim chamfered where it runs over an earlier round of the block's edge, up to and through the block's bottom");

let R  = param("R", 10.0, #{ min: 4.0, max: 10.0, unit: "mm" });
let hx = param("hx", 10.0, #{ min: 6.0, max: 20.0, unit: "mm" });
// d's cap is the largest size the geometry allows anywhere in R and hx (derived above): 20,
// a chamfer's at hx 20 (a round's is 11). Past a point's own limit the blend is refused.
let d  = param("d", 8.0, #{ min: 0.5, max: 20.0, unit: "mm" });
let second = choice("second", "chamfer", ["none", "chamfer", "round"]);

let m = box(frame([-10.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 60.0, 50.0, 20.0);
let t = box(frame([-20.0, -10.0, -10.0], [0.0, 0.0, 1.0]), 80.0, 70.0, 20.0);
let l = box(frame([0.0, -10.0, -10.0], [0.0, 0.0, 1.0]), 60.0, 70.0, 40.0);
let hole = cylinder(frame([hx, 25.0, -1.0], [0.0, 0.0, 1.0]), 5.0, 12.0);
let body = subtract(intersect(intersect(m, t), l), hole);
let rounded = round(body, between(l, t), R);
expect(rounded, #{ check: "clean" });
show(rounded);

if second != "none" {
    let out = if second == "chamfer" { chamfer(rounded, between(hole, t), d) } else { round(rounded, between(hole, t), d) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ d: [2.0, 4.0, 8.0, 8.6, 9.0, 10.0], hx: [8.0, 10.0, 12.0], second: ["chamfer"] });
sweep("through", #{ d: [8.5, 8.7, 9.0, 9.5, 9.9, 10.0, 10.2, 10.4, 10.471975511965976] });
sweep("round", #{ d: [1.0, 2.0, 3.0], second: ["round"] });
// the round's own limit at the defaults: builds to 2.3, both kernels refuse from 2.31 though
// a ball fits to 2.5 (hole-rim-range-1)
sweep("round_limit", #{ d: [2.2, 2.3, 2.31, 2.33, 2.35, 2.4, 2.45, 2.5, 2.6], second: ["round"] });
// rounds far larger where the hole is on the top plane: at hx 20 the ball has room to 11 (R 4)
sweep("round_large", #{ d: [3.0, 5.0, 7.5, 9.0, 11.0, 12.0], hx: [20.0], R: [4.0, 10.0], second: ["round"] });
// the chamfer at the break-out and past it (10 pi / 3 at R 10), and where R < 10 leaves a left
// face, the foot passing the round's lower end onto it (R 8: 9.491 down the round, 11.491 to
// the bottom; R 6: 8.420, 12.420)
sweep("break_out", #{ d: [10.4, 10.45, 10.47, 10.5, 11.0, 12.0], second: ["chamfer"] });
sweep("left_face", #{ d: [9.0, 9.4, 9.6, 10.5, 11.4, 11.6], R: [8.0], second: ["chamfer"] });
sweep("left_face_6", #{ d: [8.0, 8.6, 10.0, 12.0, 12.5], R: [6.0], second: ["chamfer"] });
// the largest chamfers: hx 20, the hole on the top plane, its foot to the front edge at 20
sweep("chamfer_large", #{ d: [10.0, 12.0, 15.0, 19.0, 20.0], hx: [20.0], second: ["chamfer"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ second: "none" });
gate(#{});
gate(#{ d: 4.0 });
gate(#{ d: 8.6 });
gate(#{ d: 9.0 });
gate(#{ d: 10.0 });
gate(#{ d: 10.471975511965976 });
gate(#{ second: "round", d: 2.0 });
