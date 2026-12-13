/*
 * Driver for main-manuscript Figure 2 and Supplementary Table S3:
 * dose--time map in the recovered-state persistence regime (beta = 8).
 *
 * For each initial dose A0 given on the command line, the model is integrated
 * on the 500x500 grid with dt = 1e-4 (src/parameters.h) up to t = 100, with the
 * circular initial patch F_in = 0.5 of radius 2 centred at (5,5), R_in = 1 and
 * a spatially uniform A_in = A0. Every 0.1 time units one row
 *
 *   A0 time total_A total_F M_inf area_percent
 *   min_A max_A min_R max_R min_F max_F log10_total_F log10_M_inf
 *
 * is written to PATH/dose_time_map/runs/A0_<A0>.txt. scripts/fig2_dose_time_map_exec.sh
 * runs the doses 0, 0.1, ..., 5.0 and concatenates the files into
 * PATH/dose_time_map/B1_A0_Tobs_map.txt, which is read by scripts/plot_fig2.py.
 *
 * Usage:  main_fig2_dose_time_map A0 [A0 ...]
 * Environment: MAP_THREADS limits the number of TBB worker threads.
 */
#include "functions.hpp"
#include "initial.hpp"
#include "parameters.h"

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <limits>
#include <chrono>
#include <memory>

#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/task_arena.h>
#include <tbb/global_control.h>

#include <sys/types.h>
#include <sys/stat.h>
#include <errno.h>

#ifndef OUTPUT_ROOT
#define OUTPUT_ROOT "./results/"
#endif
#ifndef PATH
#define PATH OUTPUT_ROOT
#endif

#ifndef MACHINE_LABEL
#define MACHINE_LABEL "macstudio"
#endif

// ============================================================================
// MATCOM Tier-B: B2-only numerical driver
//
// Purpose:
//   Quantitative comparison of analytical sufficient thresholds and empirical
//   fixed-time thresholds as alpha varies.
//
//   Revised after B1: the fixed observation time is Tobs=12 and the
//   empirical criteria are Mbar < 2.5e-2 and M_inf < 2.0e-1.
//
// Output directory:
//   PATH/TierB/summary/
//
// Required case file:
//   PATH/TierB/b2_cases.txt
// with columns:
//   case_id alpha_factor A0_min A0_max
// ============================================================================

// ----------------------------------------------------------------------------
// USER CONFIGURATION (Figure 2 / Table S3)
// ----------------------------------------------------------------------------
static const double MAP_BETA    = 8.0;    // B = beta*theta^m = 0.72 < 1, F_inf = 0.28
static const double MAP_TFINAL  = 100.0;  // sampled for 0 <= t <= 100
static const int    MAP_STRIDE  = 1000;   // output every 1000 steps (0.1 time units for dt = 1e-4)

// ----------------------------------------------------------------------------
// Utilities
// ----------------------------------------------------------------------------
static void mkdir_p(const std::string& path) {
    if (path.empty()) return;
    std::string cur;
    size_t i = 0;
    if (path[0] == '/') {
        cur = "/";
        i = 1;
    }
    while (i <= path.size()) {
        size_t j = path.find('/', i);
        std::string part = path.substr(i, j == std::string::npos ? std::string::npos : j - i);
        if (!part.empty()) {
            if (!cur.empty() && cur.back() != '/') cur += "/";
            cur += part;
            struct stat st;
            if (stat(cur.c_str(), &st) == -1) {
                if (mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) {
                    perror(("mkdir failed: " + cur).c_str());
                    exit(1);
                }
            } else if (!S_ISDIR(st.st_mode)) {
                fprintf(stderr, "Path exists but is not a directory: %s\n", cur.c_str());
                exit(1);
            }
        }
        if (j == std::string::npos) break;
        i = j + 1;
    }
}

static void make_output_dirs() {
    mkdir_p(std::string(PATH));
    mkdir_p(std::string(PATH) + "dose_time_map");
    mkdir_p(std::string(PATH) + "dose_time_map/runs");
}

static double safe_log10(double x) {
    if (x <= 0.0 || !std::isfinite(x)) return std::numeric_limits<double>::quiet_NaN();
    return std::log10(x);
}

static double domain_area() {
    return Lx * Ly;
}

static double fungal_area_percent(double **F) {
    int infected_cells = 0;
    int total_cells = (Nx - 1) * (Ny - 1);

    for (int i = 0; i < Nx - 1; i++) {
        for (int j = 0; j < Ny - 1; j++) {
            double Fav = 0.25 * (F[i][j] + F[i+1][j] + F[i][j+1] + F[i+1][j+1]);
            if (Fav >= F_area_threshold) infected_cells++;
        }
    }
    return 100.0 * (double)infected_cells / (double)total_cells;
}

static double compute_total_mass(double **U) {
    int a = 0, b = Nx - 1, c = 0, d = Ny - 1;
    double first_term = 0.0, second_term = 0.0;
    double third_term = 0.0, fourth_term = 0.0, fifth_term = 0.0;

    for (int j = 1; j < Ny - 1; j++) {
        first_term += U[a][j];
        second_term += U[b][j];
    }
    for (int i = 1; i < Nx - 1; i++) {
        third_term += U[i][c];
        fourth_term += U[i][d];
    }
    for (int i = 1; i < Nx - 1; i++) {
        for (int j = 1; j < Ny - 1; j++) {
            fifth_term += U[i][j];
        }
    }

    return 0.25 * dx * dy *
           (U[a][c] + U[a][d] + U[b][c] + U[b][d]
            + 2.0 * (first_term + second_term + third_term + fourth_term)
            + 4.0 * fifth_term);
}

static void minmax_field(double **U, double &umin, double &umax) {
    umin =  std::numeric_limits<double>::infinity();
    umax = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            umin = std::min(umin, U[i][j]);
            umax = std::max(umax, U[i][j]);
        }
    }
}

// Local Hill functions with runtime beta.
static inline double hill_f_run(double Rval, double m_run, double theta_run) {
    double Rm = std::pow(Rval, m_run);
    double thm = std::pow(theta_run, m_run);
    return Rm / (Rm + thm);
}

static inline double hill_g_run(double Rval, double beta_run, double m_run, double theta_run) {
    double Rm = std::pow(Rval, m_run);
    double thm = std::pow(theta_run, m_run);
    return beta_run * thm / (Rm + thm);
}

static inline double coefficient_dF_beta(double Fij,
                                         double r,
                                         double Fp,
                                         double Fc,
                                         double Fm,
                                         double Rval,
                                         double m_run,
                                         double theta_run,
                                         double beta_run) {
    double fR = hill_f_run(Rval, m_run, theta_run);
    double gR = hill_g_run(Rval, beta_run, m_run, theta_run);
    double reaction = fR * Fij * (1.0 - Fij) - gR * Fij;
    return Fij + r * (Fp - 2.0 * Fc + Fm) + dt * 0.5 * reaction;
}

struct Observation {
    double t;
    double total_A;
    double total_F;
    double Mbar;
    double M_inf;
    double area_percent;
    double min_A, max_A;
    double min_R, max_R;
    double min_F, max_F;
};

struct RunResult {
    std::string tag;
    double A0;
    double beta_run;
    double dA_run;
    double dF_run;
    double alpha_run;
    Observation final_obs;
    bool unstable;
    double wall_seconds;
};

struct CaseDef {
    std::string case_id;
    double alpha_factor;
    double A0_min;
    double A0_max;
};

struct EvalRecord {
    std::string case_id;
    double alpha_factor;
    double alpha_run;
    double A0;
    RunResult result;
};

static Observation collect_observation(double t, double **A, double **F, double **R) {
    Observation o;
    o.t = t;
    o.total_A = compute_total_mass(A);
    o.total_F = compute_total_mass(F);
    o.Mbar = o.total_F / domain_area();
    o.area_percent = fungal_area_percent(F);

    minmax_field(A, o.min_A, o.max_A);
    minmax_field(R, o.min_R, o.max_R);
    minmax_field(F, o.min_F, o.max_F);
    o.M_inf = o.max_F;
    return o;
}

// One output row per sampled time, in the column order read by scripts/plot_fig2.py.
static void write_observation(FILE* fout, double A0, const Observation& o) {
    fprintf(fout,
            "%.6f %.6f %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
            A0, o.t, o.total_A, o.total_F, o.M_inf, o.area_percent,
            o.min_A, o.max_A, o.min_R, o.max_R, o.min_F, o.max_F,
            safe_log10(o.total_F), safe_log10(o.M_inf));
    fflush(fout);
}

static RunResult run_simulation(
    const std::string& tag,
    double A0,
    double beta_run,
    double dA_run,
    double dF_run,
    double alpha_run,
    double t_final_requested,
    FILE* fout
) {
    auto wall0 = std::chrono::steady_clock::now();

    RunResult result;
    result.tag = tag;
    result.A0 = A0;
    result.beta_run = beta_run;
    result.dA_run = dA_run;
    result.dF_run = dF_run;
    result.alpha_run = alpha_run;
    result.unstable = false;
    result.wall_seconds = 0.0;

    double **A = mallocDouble(Nx, Ny);
    double **R = mallocDouble(Nx, Ny);
    double **F = mallocDouble(Nx, Ny);
    double **A_new = mallocDouble(Nx, Ny);
    double **R_new = mallocDouble(Nx, Ny);
    double **F_new = mallocDouble(Nx, Ny);

    double *A_Ax = mallocSingle(Nx);
    double *B_Ax = mallocSingle(Nx);
    double *C_Ax = mallocSingle(Nx);
    double *A_Ay = mallocSingle(Ny);
    double *B_Ay = mallocSingle(Ny);
    double *C_Ay = mallocSingle(Ny);
    double **x_Ax = mallocDouble(Ny, Nx);
    double **x_Ay = mallocDouble(Nx, Ny);
    double **z_Ax = mallocDouble(Ny, Nx);
    double **z_Ay = mallocDouble(Nx, Ny);

    double *A_Fx = mallocSingle(Nx);
    double *B_Fx = mallocSingle(Nx);
    double *C_Fx = mallocSingle(Nx);
    double *A_Fy = mallocSingle(Ny);
    double *B_Fy = mallocSingle(Ny);
    double *C_Fy = mallocSingle(Ny);
    double **x_Fx = mallocDouble(Ny, Nx);
    double **x_Fy = mallocDouble(Nx, Ny);
    double **z_Fx = mallocDouble(Ny, Nx);
    double **z_Fy = mallocDouble(Nx, Ny);

    double **Ax = mallocDouble(Ny, Nx);
    double **Ay = mallocDouble(Nx, Ny);
    double **Fx = mallocDouble(Ny, Nx);
    double **Fy = mallocDouble(Nx, Ny);

    double **L_Ax = mallocDouble(Lp, Nx);
    double **L_Ay = mallocDouble(Lp, Ny);
    double *U_Ax = mallocSingle(Nx);
    double *U_Ay = mallocSingle(Ny);
    double **L_Fx = mallocDouble(Lp, Nx);
    double **L_Fy = mallocDouble(Lp, Ny);
    double *U_Fx = mallocSingle(Nx);
    double *U_Fy = mallocSingle(Ny);

    double rAx = (dA_run * 0.5 * dt) / (dx * dx);
    double rAy = (dA_run * 0.5 * dt) / (dy * dy);
    double rFx = (dF_run * 0.5 * dt) / (dx * dx);
    double rFy = (dF_run * 0.5 * dt) / (dy * dy);

    srand(1);
    initialization(R, Nx, Ny, initR);
    initialization(A, Nx, Ny, A0);
    Circular(F, Nx, Ny, dx, dy,
             F_center_cx, F_center_cy,
             F_radius, F_inside, F_outside);

    for (int i = 0; i < Nx; i++) { A_Ax[i] = 1 + 2*rAx; B_Ax[i] = -rAx; C_Ax[i] = -rAx; }
    A_Ax[0] = 1 + 2*rAx; B_Ax[0] = 0.0; C_Ax[0] = -2*rAx;
    A_Ax[Nx-1] = 1 + 2*rAx; B_Ax[Nx-1] = -2*rAx; C_Ax[Nx-1] = 0.0;

    for (int j = 0; j < Ny; j++) { A_Ay[j] = 1 + 2*rAy; B_Ay[j] = -rAy; C_Ay[j] = -rAy; }
    A_Ay[0] = 1 + 2*rAy; B_Ay[0] = 0.0; C_Ay[0] = -2*rAy;
    A_Ay[Ny-1] = 1 + 2*rAy; B_Ay[Ny-1] = -2*rAy; C_Ay[Ny-1] = 0.0;
    LUx(A_Ax, B_Ax, C_Ax, L_Ax, U_Ax, Nx);
    LUy(A_Ay, B_Ay, C_Ay, L_Ay, U_Ay, Ny);

    for (int i = 0; i < Nx; i++) { A_Fx[i] = 1 + 2*rFx; B_Fx[i] = -rFx; C_Fx[i] = -rFx; }
    A_Fx[0] = 1 + 2*rFx; B_Fx[0] = 0.0; C_Fx[0] = -2*rFx;
    A_Fx[Nx-1] = 1 + 2*rFx; B_Fx[Nx-1] = -2*rFx; C_Fx[Nx-1] = 0.0;

    for (int j = 0; j < Ny; j++) { A_Fy[j] = 1 + 2*rFy; B_Fy[j] = -rFy; C_Fy[j] = -rFy; }
    A_Fy[0] = 1 + 2*rFy; B_Fy[0] = 0.0; C_Fy[0] = -2*rFy;
    A_Fy[Ny-1] = 1 + 2*rFy; B_Fy[Ny-1] = -2*rFy; C_Fy[Ny-1] = 0.0;
    LUx(A_Fx, B_Fx, C_Fx, L_Fx, U_Fx, Nx);
    LUy(A_Fy, B_Fy, C_Fy, L_Fy, U_Fy, Ny);

    int max_steps_requested = (int)std::ceil(t_final_requested / dt);
    int max_steps = std::min(iter, max_steps_requested);
    if (max_steps < max_steps_requested) {
        printf("Warning [%s]: requested final time %.6lf exceeds iter*dt %.6lf. Running to %.6lf only.\n",
               tag.c_str(), t_final_requested, iter * dt, max_steps * dt);
    }

    tbb::task_arena arena;

    write_observation(fout, A0, collect_observation(0.0, A, F, R));

    for (int k = 0; k < max_steps; k++) {
        for (int j = 0; j < Ny; j++) {
            A[0][j]      = A[1][j];
            A[Nx-1][j]   = A[Nx-2][j];
            F[0][j]      = F[1][j];
            F[Nx-1][j]   = F[Nx-2][j];
        }
        for (int i = 0; i < Nx; i++) {
            A[i][0]      = A[i][1];
            A[i][Ny-1]   = A[i][Ny-2];
            F[i][0]      = F[i][1];
            F[i][Ny-1]   = F[i][Ny-2];
        }

        arena.execute([&]{
            tbb::parallel_for(tbb::blocked_range<int>(0, Ny),
                [&](const tbb::blocked_range<int> &r) {
                    for (int j = r.begin(); j < r.end(); j++) {
                        for (int i = 0; i < Nx; i++) {
                            int jp = (j == Ny - 1) ? j - 1 : j + 1;
                            int jm = (j == 0)      ? j + 1 : j - 1;
                            Ax[j][i] = coefficient_dA(A[i][j], rAy,
                                                      A[i][jp], A[i][j], A[i][jm],
                                                      F[i][j], alpha_run);
                            Fx[j][i] = coefficient_dF_beta(F[i][j], rFy,
                                                           F[i][jp], F[i][j], F[i][jm],
                                                           R[i][j], m, theta, beta_run);
                        }
                        solx(L_Ax, U_Ax, &Ax[j][0], &z_Ax[j][0], &x_Ax[j][0], Nx);
                        solx(L_Fx, U_Fx, &Fx[j][0], &z_Fx[j][0], &x_Fx[j][0], Nx);
                        for (int i = 0; i < Nx; i++) {
                            A_new[i][j] = x_Ax[j][i];
                            F_new[i][j] = x_Fx[j][i];
                            R_new[i][j] = R[i][j] + dt * (eps * (1.0 - R[i][j]) - A[i][j] * R[i][j]);
                        }
                    }
                });
        });

        arena.execute([&]{
            tbb::parallel_for(tbb::blocked_range<int>(0, Nx),
                [&](const tbb::blocked_range<int> &r) {
                    for (int i = r.begin(); i < r.end(); i++) {
                        for (int j = 0; j < Ny; j++) {
                            int ip = (i == Nx - 1) ? i - 1 : i + 1;
                            int im = (i == 0)      ? i + 1 : i - 1;
                            Ay[i][j] = coefficient_dA(A_new[i][j], rAx,
                                                      A_new[ip][j], A_new[i][j], A_new[im][j],
                                                      F_new[i][j], alpha_run);
                            Fy[i][j] = coefficient_dF_beta(F_new[i][j], rFx,
                                                           F_new[ip][j], F_new[i][j], F_new[im][j],
                                                           R_new[i][j], m, theta, beta_run);
                        }
                        soly(L_Ay, U_Ay, &Ay[i][0], &z_Ay[i][0], &x_Ay[i][0], Ny);
                        soly(L_Fy, U_Fy, &Fy[i][0], &z_Fy[i][0], &x_Fy[i][0], Ny);
                        for (int j = 0; j < Ny; j++) {
                            A[i][j] = x_Ay[i][j];
                            if (A[i][j] < 0.0) A[i][j] = 0.0;
                            F[i][j] = x_Fy[i][j];
                            if (F[i][j] < 0.0) F[i][j] = 0.0;
                            if (F[i][j] > 1.0) F[i][j] = 1.0;
                            R[i][j] = R_new[i][j];
                            if (R[i][j] < 0.0) R[i][j] = 0.0;
                            if (R[i][j] > 1.0) R[i][j] = 1.0;
                        }
                    }
                });
        });

        if (!std::isfinite(F[Nx/2][Ny/2]) || !std::isfinite(A[Nx/2][Ny/2]) || !std::isfinite(R[Nx/2][Ny/2])) {
            printf("Unstable at step %d (t = %.6lf).\n", k+1, (k+1)*dt);
            result.unstable = true;
            break;
        }

        if ((k + 1) % MAP_STRIDE == 0) {
            write_observation(fout, A0, collect_observation((k + 1) * dt, A, F, R));
        }
    }

    result.final_obs = collect_observation(max_steps * dt, A, F, R);

    freeMallocDouble(L_Ax, Lp); freeMallocDouble(L_Ay, Lp);
    freeMallocDouble(L_Fx, Lp); freeMallocDouble(L_Fy, Lp);
    freeMallocSingle(U_Ax); freeMallocSingle(U_Ay);
    freeMallocSingle(U_Fx); freeMallocSingle(U_Fy);

    freeMallocDouble(A, Nx); freeMallocDouble(A_new, Nx);
    freeMallocDouble(R, Nx); freeMallocDouble(R_new, Nx);
    freeMallocDouble(F, Nx); freeMallocDouble(F_new, Nx);

    freeMallocDouble(x_Ax, Ny); freeMallocDouble(x_Ay, Nx);
    freeMallocDouble(z_Ax, Ny); freeMallocDouble(z_Ay, Nx);
    freeMallocSingle(A_Ax); freeMallocSingle(B_Ax); freeMallocSingle(C_Ax);
    freeMallocSingle(A_Ay); freeMallocSingle(B_Ay); freeMallocSingle(C_Ay);

    freeMallocDouble(x_Fx, Ny); freeMallocDouble(x_Fy, Nx);
    freeMallocDouble(z_Fx, Ny); freeMallocDouble(z_Fy, Nx);
    freeMallocSingle(A_Fx); freeMallocSingle(B_Fx); freeMallocSingle(C_Fx);
    freeMallocSingle(A_Fy); freeMallocSingle(B_Fy); freeMallocSingle(C_Fy);

    freeMallocDouble(Ax, Ny); freeMallocDouble(Ay, Nx);
    freeMallocDouble(Fx, Ny); freeMallocDouble(Fy, Nx);

    auto wall1 = std::chrono::steady_clock::now();
    result.wall_seconds = std::chrono::duration<double>(wall1 - wall0).count();

    return result;
}


int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s A0 [A0 ...]\n", argv[0]);
        return 1;
    }

    int n_threads = 0;
    if (const char* env = std::getenv("MAP_THREADS")) n_threads = std::atoi(env);
    std::unique_ptr<tbb::global_control> gc;
    if (n_threads > 0) {
        gc.reset(new tbb::global_control(tbb::global_control::max_allowed_parallelism, (size_t)n_threads));
    }

    make_output_dirs();

    for (int a = 1; a < argc; a++) {
        double A0 = std::atof(argv[a]);
        char fname[512];
        snprintf(fname, sizeof(fname), "%sdose_time_map/runs/A0_%.3f.txt", PATH, A0);
        FILE* fout = fopen(fname, "w");
        if (!fout) { perror(fname); return 1; }
        fprintf(fout, "# Figure 2 dose-time map: beta=%.3f alpha=%.3f dA=%.4f dF=%.4f Nx=%d Ny=%d dt=%.1e F_in=%.3f radius=%.3f\n",
                MAP_BETA, alpha, dA, dF, Nx, Ny, dt, F_inside, F_radius);
        fprintf(fout, "# A0 time total_A total_F M_inf area_percent min_A max_A min_R max_R min_F max_F log10_total_F log10_M_inf\n");

        char tag[64];
        snprintf(tag, sizeof(tag), "A0_%.3f", A0);
        RunResult r = run_simulation(tag, A0, MAP_BETA, dA, dF, alpha, MAP_TFINAL, fout);
        fclose(fout);

        printf("[%s] A0=%.3f beta=%.3f t=%.1f Mbar=%.6e Minf=%.6e area=%.6f%% unstable=%d wall=%.1fs\n",
               MACHINE_LABEL, A0, MAP_BETA, r.final_obs.t, r.final_obs.Mbar, r.final_obs.M_inf,
               r.final_obs.area_percent, (int)r.unstable, r.wall_seconds);
        fflush(stdout);
        if (r.unstable) return 2;
    }
    return 0;
}
