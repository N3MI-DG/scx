/* Written for solidcorex. Apache-2.0.
   PF6356 ramp_pinched_round: DIAGNOSTIC, not the case's targets. The targets are the selected
   edge's round (the envelope in ../../ramp_pinched_round.rs); this is a second way to its volume
   that shares none of its formulas: an opening by an r-ball, summed over columns.
   Not built by cargo: `cc -O2 -fopenmp open.c -lm -o open; ./open r ramp crease gap h [hc] [MODE]`
   (degrees; h the column step, hc the coarse search step, 0.1 when not given).
   Frame: plate x>=0, z<=20 (y extended both ways, cut to 0..40 after); block y>=25, z>=20, below
   the ramp plane n.p <= dpl, n = (-sin a cos c, -sin a sin c, cos a), through (g, 40, 20).
   Feasible centre: cx >= r and dist(c, air) >= r. MODE picks the air above z 20:
     (none)   {y<25} U wedge{z>=20, n.p>=dpl}: the FULL opening. It also rounds the block's front
              edge (y 25), a second edge nobody selected, inside x < r and even for r <= g + 15 tan c
              (r 5, crease 20: 0.033 mm3 at ramp 60), so it is not the selected round's volume.
     local    the wedge alone: top face, crease and ramp carried on past y 25. This estimates the
              selected round for g < r <= g + 15 tan c; outside that it means nothing.
     noblock  the half-space z>=20: the plain cylinder.
   G(cx,cy) = highest feasible cz (exact distances, bisection). Column top of the opening
   Zk = max_c G(c) + sqrt(r^2 - |p-c|^2): coarse table search + pattern refinement on exact G.
   Removed volume over y 0..40, x < r, as the difference from the plain cylinder's. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static double R, nx, ny, nz, dpl, ux, uy, gx;
static int noblock, local;
static double dist_wedge(double cx, double cy, double cz) {
  double a = 20 - cz, b = dpl - (nx * cx + ny * cy + nz * cz);
  if (a <= 0 && b <= 0) return 0;
  if (a > 0 && a * nz >= b) return a;
  if (b > 0 && b * nz >= a) return b;
  double vx = cx - gx, vy = cy - 40, vz = cz - 20, t = vx * ux + vy * uy;
  vx -= t * ux; vy -= t * uy;
  return sqrt(vx * vx + vy * vy + vz * vz);
}
static int feas(double cx, double cy, double cz) {
  if (cx < R) return 0;
  double qa = 20 - cz > 0 ? 20 - cz : 0, qb = cy - 25 > 0 ? cy - 25 : 0;
  if (noblock) return qa >= R;
  if (!local && qa * qa + qb * qb < R * R) return 0;
  return dist_wedge(cx, cy, cz) >= R;
}
static double G(double cx, double cy) {
  if (cx < R) return -1e9;
  double lo = 20 - R, hi = 60;
  for (int i = 0; i < 64; i++) {
    double m = 0.5 * (lo + hi);
    if (feas(cx, cy, m)) lo = m; else hi = m;
  }
  return lo;
}
static double f(double px, double py, double cx, double cy) {
  double q = R * R - (px - cx) * (px - cx) - (py - cy) * (py - cy);
  if (q < 0 || cx < R) return -1e9;
  return G(cx, cy) + sqrt(q);
}
static double top(double px, double py) {
  if (noblock || py < 25) return 20;
  double s = (dpl - nx * px - ny * py) / nz;
  return s > 20 ? s : 20;
}
int main(int argc, char **argv) {
  R = atof(argv[1]);
  double a = atof(argv[2]) * M_PI / 180, c = atof(argv[3]) * M_PI / 180;
  gx = atof(argv[4]);
  double h = atof(argv[5]), hc = argc > 6 ? atof(argv[6]) : 0.1;
  noblock = argc > 7 && !strcmp(argv[7], "noblock");
  local = argc > 7 && !strcmp(argv[7], "local");
  if (argc > 7 && !noblock && !local) { fprintf(stderr, "MODE is local or noblock\n"); return 2; }
  nx = -sin(a) * cos(c); ny = -sin(a) * sin(c); nz = cos(a);
  dpl = nx * gx + ny * 40 + nz * 20;
  double ul = hypot(nx, ny); ux = -ny / ul; uy = nx / ul;
  double y0 = 25 - R; /* below: every reachable centre has cy < 25, the plain cylinder */
  int NX = (int)lround(R / h), NY = (int)lround((40 - y0) / h);
  /* coarse G table: cx in [R, 2R], cy in [y0 - R, 40 + R] */
  int TX = (int)ceil(R / hc) + 1, TY = (int)ceil((40 - y0 + 2 * R) / hc) + 1;
  double *T = malloc(sizeof(double) * TX * TY);
#pragma omp parallel for
  for (int i = 0; i < TX; i++)
    for (int j = 0; j < TY; j++) T[i * TY + j] = G(R + i * hc, y0 - R + j * hc);
  double V = 0;
#pragma omp parallel for reduction(+ : V) schedule(dynamic)
  for (int ix = 0; ix < NX; ix++) {
    double px = (ix + 0.5) * h;
    for (int iy = 0; iy < NY; iy++) {
      double py = y0 + (iy + 0.5) * h, best = -1e9, bx = R, by = py;
      for (int i = 0; i < TX; i++) {
        double cx = R + i * hc, dx = px - cx;
        if (fabs(dx) > R) continue;
        int j0 = (int)floor((py - R - (y0 - R)) / hc), j1 = (int)ceil((py + R - (y0 - R)) / hc);
        if (j0 < 0) j0 = 0;
        if (j1 > TY - 1) j1 = TY - 1;
        for (int j = j0; j <= j1; j++) {
          double cy = y0 - R + j * hc, q = R * R - dx * dx - (py - cy) * (py - cy);
          if (q < 0) continue;
          double z = T[i * TY + j] + sqrt(q);
          if (z > best) { best = z; bx = cx; by = cy; }
        }
      }
      /* pattern refinement on the exact G */
      double s = hc;
      best = f(px, py, bx, by);
      while (s > 1e-9) {
        int moved = 0;
        for (int di = -1; di <= 1; di++)
          for (int dj = -1; dj <= 1; dj++) {
            if (!di && !dj) continue;
            double z = f(px, py, bx + di * s, by + dj * s);
            if (z > best + 1e-15) { best = z; bx += di * s; by += dj * s; moved = 1; }
          }
        if (!moved) s *= 0.5;
      }
      double t = top(px, py);
      double zc = 20 - R + sqrt(R * R - (px - R) * (px - R));
      V += ((t > best ? t - best : 0) - (20 - zc)) * h * h;
    }
  }
  double k = 1 - M_PI / 4;
  printf("%s: r %g ramp %g crease %g gap %g h %g hc %g: removed %.6f (minus the cylinder's %.6f; k r^2 40 = %.6f)\n",
         noblock ? "noblock" : local ? "local" : "full", R, atof(argv[2]), atof(argv[3]), gx, h, hc, V + k * R * R * 40, V, k * R * R * 40);
  return 0;
}
