#include <iostream>
#include <vector>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <fstream>
#include <iomanip>
#include <string>
#include <sstream>
#include <cstdint>
#include <map>
#include <omp.h>

// Channel Geometry: Lx = 30, Ly = 30, Lz = 100
const int LX = 30;
const int LY = 30;
const int LZ = 100;
const int TOTAL_SITES = LX * LY * LZ; // 90,000
const int LAYER_AREA = LX * LY;       // 900

// Interaction Parameters:
// Intra-cellular repulsions: e_AA = 0.0, e_BB = 0.0, e_CC = 0.0
// Inter-cellular attractions: e_AB = -0.0, e_BC = -0.0, e_AC = -0.0
// Plasma interfaces: e_AD = 3.0, e_BD = 0.0, e_CD = 0.0, e_DD = 0.0
// Scaled by 10 for integer lookup table (e_AD = 3.0 -> 30)
const int E_INT_10[4][4] = {
    // A      B     C     D
    {   0,    0,    0,   30 }, // A (0 - RBC)
    {   0,    0,    0,    0 }, // B (1 - WBC)
    {   0,    0,    0,    0 }, // C (2 - Platelets)
    {  30,    0,    0,    0 }  // D (3 - Plasma Medium)
};

// Maximum allowed particles per layer:
// v_A = 0.45 * 900 = 405, v_B = 0.00 = 0, v_C = 0.00 = 0
const int MAX_COUNT[3] = {405, 0, 0};

// Maximum total particles in system allowing fluctuation delta_v_A = 0.01:
// (0.45 + 0.01) * 90,000 = 41,400
const int MAX_TOTAL_PARTS[3] = {
    (int)((0.45 + 0.01) * TOTAL_SITES),
    0,
    0
};

// Fast PRNG: Xoshiro256++
struct FastRng {
    uint64_t s[4];
    static inline uint64_t rotl(const uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    FastRng(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    inline uint64_t next64() {
        const uint64_t result = rotl(s[0] + s[3], 23) + s[0];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
    inline uint32_t next32() {
        return (uint32_t)next64();
    }
    inline double next_double() {
        return (next64() >> 11) * (1.0 / (1ULL << 53));
    }
};

// Global precomputed lattice topology
int nbr[TOTAL_SITES][6];

void init_topology() {
    for (int z = 0; z < LZ; ++z) {
        for (int y = 0; y < LY; ++y) {
            for (int x = 0; x < LX; ++x) {
                int s = (z * LY + y) * LX + x;
                nbr[s][0] = (z * LY + y) * LX + ((x + 1) % LX);              // +x (periodic)
                nbr[s][1] = (z * LY + y) * LX + ((x - 1 + LX) % LX);         // -x (periodic)
                nbr[s][2] = (z * LY + ((y + 1) % LY)) * LX + x;              // +y (periodic)
                nbr[s][3] = (z * LY + ((y - 1 + LY)) % LY) * LX + x;         // -y (periodic)
                nbr[s][4] = (z + 1 < LZ) ? ((z + 1) * LY + y) * LX + x : -2; // +z (open exit domain at z=Lz)
                nbr[s][5] = (z - 1 >= 0) ? ((z - 1) * LY + y) * LX + x : -1; // -z (rigid wall below z=1)
            }
        }
    }
}

// Direction offsets: 0:+x, 1:-x, 2:+y, 3:-y, 4:+z, 5:-z
const int DIR_DZ[6] = {0, 0, 0, 0, 1, -1};
const int DIR_DX[6] = {1, -1, 0, 0, 0, 0};
const int DIR_DY[6] = {0, 0, 1, -1, 0, 0};

struct SnapshotParticle {
    int type;
    int x, y, z;
};

struct Snapshot {
    int step;
    std::vector<SnapshotParticle> parts;
};

struct ClusterParticle {
    int rank;
    int mass;
    double rg;
    int x, y, z;
};

struct ClusterInfo {
    int mass;
    double rg;
    std::vector<int> sites;
};

struct ClusterSample {
    int step;
    int num_clusters;
    double avg_mass;
    ClusterInfo top[3];
    std::vector<ClusterInfo> all_clusters;
};

struct SimResult {
    double Ez;
    int sample_id;
    std::vector<int> flux_bins;
    std::vector<double> in_flux_A, out_flux_A;
    std::vector<double> in_flux_B, out_flux_B;
    std::vector<double> in_flux_C, out_flux_C;
    std::vector<double> in_flux_tot, out_flux_tot;

    double asymp_in_A, asymp_out_A, asymp_j_A;
    double asymp_in_B, asymp_out_B, asymp_j_B;
    double asymp_in_C, asymp_out_C, asymp_j_C;
    double asymp_in_tot, asymp_out_tot, asymp_j_tot;

    std::vector<double> dens_A, dens_B, dens_C, dens_tot;
    // Snapshot density profiles at t = 1, t_mid, t_final
    std::vector<double> dens_t1_A, dens_tmid_A, dens_tfinal_A;

    std::vector<int> sample_times;
    std::vector<double> rms_part_x[3], rms_part_y[3], rms_part_z[3], rms_part_tot[3];
    std::vector<double> rms_cm_x[3], rms_cm_y[3], rms_cm_z[3], rms_cm_tot[3];
    std::vector<double> rms_cm_tot_x, rms_cm_tot_y, rms_cm_tot_z, rms_cm_tot_all;

    std::vector<ClusterSample> cluster_samples;
    std::vector<ClusterParticle> top_cluster_particles;
    double run_time_sec;
};

void evaluate_clusters(const std::vector<int8_t>& grid_type, std::vector<ClusterInfo>& clusters, bool store_sites = false) {
    clusters.clear();
    std::vector<uint8_t> visited(TOTAL_SITES, 0);

    struct Node { int s, ux, uy, uz; };
    std::vector<Node> q;
    q.reserve(50000);
    std::vector<int> px, py, pz;
    px.reserve(50000); py.reserve(50000); pz.reserve(50000);
    std::vector<int> cl_sites;
    if (store_sites) cl_sites.reserve(50000);

    for (int s0 = 0; s0 < TOTAL_SITES; ++s0) {
        if (grid_type[s0] == 0 && !visited[s0]) { // Component 0 is RBC (A)
            visited[s0] = 1;
            q.clear();
            px.clear(); py.clear(); pz.clear();
            if (store_sites) cl_sites.clear();

            int sx = s0 % LX;
            int sy = (s0 / LX) % LY;
            int sz = s0 / LAYER_AREA;

            q.push_back({s0, sx, sy, sz});
            px.push_back(sx);
            py.push_back(sy);
            pz.push_back(sz);
            if (store_sites) cl_sites.push_back(s0);

            size_t head = 0;
            while (head < q.size()) {
                Node cur = q[head++];
                for (int d = 0; d < 6; ++d) {
                    int ns = nbr[cur.s][d];
                    if (ns >= 0 && grid_type[ns] == 0 && !visited[ns]) {
                        visited[ns] = 1;
                        int nux = cur.ux + DIR_DX[d];
                        int nuy = cur.uy + DIR_DY[d];
                        int nuz = cur.uz + DIR_DZ[d];
                        q.push_back({ns, nux, nuy, nuz});
                        px.push_back(nux);
                        py.push_back(nuy);
                        pz.push_back(nuz);
                        if (store_sites) cl_sites.push_back(ns);
                    }
                }
            }

            int m = (int)px.size();
            double cm_x = 0.0, cm_y = 0.0, cm_z = 0.0;
            for (int i = 0; i < m; ++i) {
                cm_x += px[i]; cm_y += py[i]; cm_z += pz[i];
            }
            cm_x /= m; cm_y /= m; cm_z /= m;

            double sq_dist = 0.0;
            for (int i = 0; i < m; ++i) {
                double dx = px[i] - cm_x;
                double dy = py[i] - cm_y;
                double dz = pz[i] - cm_z;
                sq_dist += (dx * dx + dy * dy + dz * dz);
            }
            double rg = std::sqrt(sq_dist / m);

            ClusterInfo ci;
            ci.mass = m;
            ci.rg = rg;
            if (store_sites) ci.sites = cl_sites;
            clusters.push_back(ci);
        }
    }

    std::sort(clusters.begin(), clusters.end(), [](const ClusterInfo& a, const ClusterInfo& b) {
        return a.mass > b.mass;
    });
}

SimResult run_simulation(double Ez, double T_TEMP, int sample_id, uint64_t seed, int total_steps, int asymp_start,
                         bool record_anim, std::vector<Snapshot>& out_anim) {
    auto t_start = std::chrono::high_resolution_clock::now();

    SimResult res;
    res.Ez = Ez;
    res.sample_id = sample_id;
    res.dens_A.assign(LZ, 0.0);
    res.dens_B.assign(LZ, 0.0);
    res.dens_C.assign(LZ, 0.0);
    res.dens_tot.assign(LZ, 0.0);
    res.dens_t1_A.assign(LZ, 0.0);
    res.dens_tmid_A.assign(LZ, 0.0);
    res.dens_tfinal_A.assign(LZ, 0.0);

    // Precompute acceptance table for this (T, Ez)
    // deltaE = deltaV - Ez * deltaz = (v * 0.1) - Ez * deltaz
    // deltaz in {-1, 0, 1} -> dz_idx = dz + 1 in {0, 1, 2}
    // v in [-700, 700] -> offset 700
    uint32_t local_acc_table[1500][3];
    for (int v = -700; v <= 700; ++v) {
        double dV = v * 0.1;
        for (int dz_idx = 0; dz_idx < 3; ++dz_idx) {
            int dz = dz_idx - 1;
            double dE = dV - Ez * dz;
            if (dE <= 0.0) {
                local_acc_table[v + 700][dz_idx] = 0xFFFFFFFFU;
            } else {
                double p = std::exp(-dE / T_TEMP);
                local_acc_table[v + 700][dz_idx] = (uint32_t)(p * 4294967295.0);
            }
        }
    }

    FastRng rng(seed);

    int delta_leave[4][4];
    int delta_enter[4][4];
    for (int p = 0; p < 4; ++p) {
        for (int c = 0; c < 4; ++c) {
            delta_leave[p][c] = E_INT_10[3][c] - E_INT_10[p][c];
            delta_enter[p][c] = E_INT_10[p][c] - E_INT_10[3][c];
        }
    }

    // 3 = empty plasma, 0 = A, 1 = B, 2 = C
    std::vector<int8_t> grid_type(TOTAL_SITES, 3);
    std::vector<int> grid_p_idx(TOTAL_SITES, -1);

    std::vector<uint8_t> part_type;
    part_type.reserve(50000);
    std::vector<int> part_s;
    part_s.reserve(50000);
    std::vector<uint8_t> part_z;
    part_z.reserve(50000);
    std::vector<int> part_ux, part_uy, part_uz;
    part_ux.reserve(50000); part_uy.reserve(50000); part_uz.reserve(50000);
    std::vector<int> part_iux, part_iuy, part_iuz;
    part_iux.reserve(50000); part_iuy.reserve(50000); part_iuz.reserve(50000);

    int layer_count[3][LZ];
    for (int p = 0; p < 3; ++p) {
        for (int z = 0; z < LZ; ++z) layer_count[p][z] = 0;
    }
    int n_parts = 0;
    int n_parts_type[3] = {0, 0, 0};

    // Layer-by-layer initial placement: v_A = 0.45, v_B = 0.00, v_C = 0.00, v_D = 0.55
    for (int z = 0; z < LZ; ++z) {
        std::vector<int> ls(LAYER_AREA);
        std::iota(ls.begin(), ls.end(), 0);
        for (int i = LAYER_AREA - 1; i > 0; --i) {
            int j = (int)(rng.next_double() * (i + 1));
            std::swap(ls[i], ls[j]);
        }
        int c_idx = 0;
        for (int ptype = 0; ptype < 3; ++ptype) {
            for (int k = 0; k < MAX_COUNT[ptype]; ++k) {
                int s_in_layer = ls[c_idx++];
                int s = z * LAYER_AREA + s_in_layer;
                int x = s % LX, y = (s / LX) % LY;
                int idx = n_parts++;
                grid_type[s] = (int8_t)ptype; grid_p_idx[s] = idx;
                part_type.push_back((uint8_t)ptype); part_s.push_back(s); part_z.push_back((uint8_t)z);
                part_ux.push_back(x); part_uy.push_back(y); part_uz.push_back(z);
                part_iux.push_back(x); part_iuy.push_back(y); part_iuz.push_back(z);
                layer_count[ptype][z]++; n_parts_type[ptype]++;
            }
        }
    }

    double cm_cum_dx[3] = {0.0, 0.0, 0.0};
    double cm_cum_dy[3] = {0.0, 0.0, 0.0};
    double cm_cum_dz[3] = {0.0, 0.0, 0.0};
    double cm_cum_tot_dx = 0.0, cm_cum_tot_dy = 0.0, cm_cum_tot_dz = 0.0;

    int64_t asymp_step_count = 0;
    int64_t asymp_in_cnt[3] = {0, 0, 0};
    int64_t asymp_out_cnt[3] = {0, 0, 0};

    int anim_interval = std::max(1, total_steps / 30);
    int flux_interval = std::max(1, total_steps / 100);
    int mid_step = total_steps / 2;

    // Direct pointers for cache speed
    int8_t* __restrict gtype = grid_type.data();
    int* __restrict gp_idx = grid_p_idx.data();
    int* __restrict ps = part_s.data();
    uint8_t* __restrict ptype_arr = part_type.data();
    uint8_t* __restrict pz_arr = part_z.data();
    int* __restrict pux = part_ux.data();
    int* __restrict puy = part_uy.data();
    int* __restrict puz = part_uz.data();

    // Main Monte Carlo loop
    for (int step = 0; step < total_steps; ++step) {
        int cur_n = n_parts;
        int step_in[3] = {0, 0, 0};
        int step_out[3] = {0, 0, 0};
        int step_dx[3] = {0, 0, 0};
        int step_dy[3] = {0, 0, 0};
        int step_dz[3] = {0, 0, 0};

        for (int iter = 0; iter < cur_n; ++iter) {
            uint64_t rand_val = rng.next64();
            uint32_t r1 = (uint32_t)rand_val;
            uint32_t r2 = (uint32_t)(rand_val >> 32);

            int p_idx = (uint32_t)(((uint64_t)r1 * (uint64_t)cur_n) >> 32);
            int cs = ps[p_idx];
            int ptype = ptype_arr[p_idx];
            int cz = pz_arr[p_idx];

            int dir = (uint32_t)(((uint64_t)r2 * 6ULL) >> 32);

            int ns = nbr[cs][dir];
            if (ns == -1) continue; // Below bottom rigid wall (z < 1)

            if (ns == -2) {
                // Outflow at top layer z = LZ - 1 (attempt to step to Lz + 1, dz = +1)
                int v_diff = 0;
                const int* __restrict nbr_cs = nbr[cs];
                const int* __restrict d_leave = delta_leave[ptype];
                for (int d = 0; d < 6; ++d) {
                    int adj = nbr_cs[d];
                    int col = (adj >= 0) ? (int)gtype[adj] : 3;
                    v_diff += d_leave[col];
                }
                if (local_acc_table[v_diff + 700][2] == 0xFFFFFFFFU || rng.next32() < local_acc_table[v_diff + 700][2]) {
                    gtype[cs] = 3;
                    gp_idx[cs] = -1;
                    layer_count[ptype][cz]--;
                    n_parts_type[ptype]--;
                    step_out[ptype]++;
                    step_dz[ptype] += 1;

                    int last_idx = n_parts - 1;
                    if (p_idx != last_idx) {
                        int last_s = ps[last_idx];
                        ptype_arr[p_idx] = ptype_arr[last_idx];
                        ps[p_idx] = last_s;
                        pz_arr[p_idx] = pz_arr[last_idx];
                        pux[p_idx] = pux[last_idx];
                        puy[p_idx] = puy[last_idx];
                        puz[p_idx] = puz[last_idx];
                        part_iux[p_idx] = part_iux[last_idx];
                        part_iuy[p_idx] = part_iuy[last_idx];
                        part_iuz[p_idx] = part_iuz[last_idx];
                        gp_idx[last_s] = p_idx;
                    }
                    part_type.pop_back(); ptype_arr = part_type.data();
                    part_s.pop_back(); ps = part_s.data();
                    part_z.pop_back(); pz_arr = part_z.data();
                    part_ux.pop_back(); pux = part_ux.data();
                    part_uy.pop_back(); puy = part_uy.data();
                    part_uz.pop_back(); puz = part_uz.data();
                    part_iux.pop_back();
                    part_iuy.pop_back();
                    part_iuz.pop_back();
                    n_parts--;
                    cur_n--;
                }
                continue;
            }

            // Normal internal lattice move
            if (gtype[ns] != 3) continue; // Hardcore exclusion (site already occupied)

            int nz = cz + DIR_DZ[dir];
            if (layer_count[ptype][nz] >= MAX_COUNT[ptype]) continue;

            int dz = DIR_DZ[dir];
            int dz_idx = dz + 1;

            int v_diff = 0;
            const int* __restrict nbr_cs = nbr[cs];
            const int* __restrict nbr_ns = nbr[ns];
            const int* __restrict d_leave = delta_leave[ptype];
            const int* __restrict d_enter = delta_enter[ptype];

            for (int d = 0; d < 6; ++d) {
                if (d != dir) {
                    int adj_i = nbr_cs[d];
                    int col_i = (adj_i >= 0) ? (int)gtype[adj_i] : 3;
                    v_diff += d_leave[col_i];
                }
            }
            int opp_dir = dir ^ 1;
            for (int d = 0; d < 6; ++d) {
                if (d != opp_dir) {
                    int adj_j = nbr_ns[d];
                    int col_j = (adj_j >= 0) ? (int)gtype[adj_j] : 3;
                    v_diff += d_enter[col_j];
                }
            }

            if (local_acc_table[v_diff + 700][dz_idx] == 0xFFFFFFFFU || rng.next32() < local_acc_table[v_diff + 700][dz_idx]) {
                gtype[cs] = 3;
                gp_idx[cs] = -1;
                gtype[ns] = (int8_t)ptype;
                gp_idx[ns] = p_idx;
                ps[p_idx] = ns;
                pz_arr[p_idx] = (uint8_t)nz;

                pux[p_idx] += DIR_DX[dir];
                puy[p_idx] += DIR_DY[dir];
                puz[p_idx] += dz;

                layer_count[ptype][cz]--;
                layer_count[ptype][nz]++;

                step_dx[ptype] += DIR_DX[dir];
                step_dy[ptype] += DIR_DY[dir];
                step_dz[ptype] += dz;

                // Reservoir replenishment at bottom layer: z = 0 -> z = 1 (physical z=1 to z=2)
                if (cz == 0 && nz == 1) {
                    step_in[ptype]++;
                    // Replace by the same type of particle at the vacated site cs
                    if (layer_count[ptype][0] < MAX_COUNT[ptype] &&
                        n_parts_type[ptype] + 1 <= MAX_TOTAL_PARTS[ptype]) {
                        int new_idx = n_parts++;
                        gtype[cs] = (int8_t)ptype;
                        gp_idx[cs] = new_idx;
                        part_type.push_back((uint8_t)ptype); ptype_arr = part_type.data();
                        part_s.push_back(cs); ps = part_s.data();
                        part_z.push_back(0); pz_arr = part_z.data();
                        int rx = cs % LX, ry = (cs / LX) % LY;
                        part_ux.push_back(rx); pux = part_ux.data();
                        part_uy.push_back(ry); puy = part_uy.data();
                        part_uz.push_back(0);  puz = part_uz.data();
                        part_iux.push_back(rx);
                        part_iuy.push_back(ry);
                        part_iuz.push_back(0);
                        layer_count[ptype][0]++;
                        n_parts_type[ptype]++;
                    }
                }
            }
        }

        // Snapshot density profiles at t=0 (t=1 physically), t=mid, t=final
        if (step == 0) {
            for (int z = 0; z < LZ; ++z) {
                res.dens_t1_A[z] = (double)layer_count[0][z] / LAYER_AREA;
            }
        } else if (step == mid_step) {
            for (int z = 0; z < LZ; ++z) {
                res.dens_tmid_A[z] = (double)layer_count[0][z] / LAYER_AREA;
            }
        } else if (step == total_steps - 1) {
            for (int z = 0; z < LZ; ++z) {
                res.dens_tfinal_A[z] = (double)layer_count[0][z] / LAYER_AREA;
            }
        }

        // Center of mass displacements
        for (int p = 0; p < 3; ++p) {
            if (n_parts_type[p] > 0) {
                cm_cum_dx[p] += (double)step_dx[p] / n_parts_type[p];
                cm_cum_dy[p] += (double)step_dy[p] / n_parts_type[p];
                cm_cum_dz[p] += (double)step_dz[p] / n_parts_type[p];
            }
        }
        if (n_parts > 0) {
            cm_cum_tot_dx += (double)(step_dx[0] + step_dx[1] + step_dx[2]) / n_parts;
            cm_cum_tot_dy += (double)(step_dy[0] + step_dy[1] + step_dy[2]) / n_parts;
            cm_cum_tot_dz += (double)(step_dz[0] + step_dz[1] + step_dz[2]) / n_parts;
        }

        // Dynamic flux binning (100 bins across total_steps)
        if ((step + 1) % flux_interval == 0 || step == total_steps - 1) {
            res.flux_bins.push_back(step + 1);
            res.in_flux_A.push_back((double)step_in[0]);
            res.out_flux_A.push_back((double)step_out[0]);
            res.in_flux_B.push_back((double)step_in[1]);
            res.out_flux_B.push_back((double)step_out[1]);
            res.in_flux_C.push_back((double)step_in[2]);
            res.out_flux_C.push_back((double)step_out[2]);

            res.in_flux_tot.push_back((double)(step_in[0] + step_in[1] + step_in[2]));
            res.out_flux_tot.push_back((double)(step_out[0] + step_out[1] + step_out[2]));
        }

        // Asymptotic window collection (t >= asymp_start)
        if (step >= asymp_start) {
            asymp_step_count++;
            for (int p = 0; p < 3; ++p) {
                asymp_in_cnt[p] += step_in[p];
                asymp_out_cnt[p] += step_out[p];
            }

            for (int z = 0; z < LZ; ++z) {
                res.dens_A[z] += (double)layer_count[0][z] / LAYER_AREA;
                res.dens_B[z] += (double)layer_count[1][z] / LAYER_AREA;
                res.dens_C[z] += (double)layer_count[2][z] / LAYER_AREA;
                res.dens_tot[z] += (double)(layer_count[0][z] + layer_count[1][z] + layer_count[2][z]) / LAYER_AREA;
            }

            int cl_interval = std::max(200, (total_steps - asymp_start) / 10);
            if (step % cl_interval == 0 || step == total_steps - 1) {
                bool store_sites_final = (step == total_steps - 1);
                std::vector<ClusterInfo> clusters;
                evaluate_clusters(grid_type, clusters, store_sites_final);

                ClusterSample csamp;
                csamp.step = step;
                csamp.num_clusters = (int)clusters.size();
                double total_m = 0;
                for (const auto& cl : clusters) total_m += cl.mass;
                csamp.avg_mass = (clusters.empty()) ? 0.0 : (total_m / clusters.size());

                for (int rank = 0; rank < 3; ++rank) {
                    if (rank < (int)clusters.size()) {
                        csamp.top[rank] = clusters[rank];
                    } else {
                        csamp.top[rank] = {0, 0.0, {}};
                    }
                }
                csamp.all_clusters = clusters;
                res.cluster_samples.push_back(csamp);

                // Store particles for the top 3 clusters at the final step
                if (store_sites_final) {
                    res.top_cluster_particles.clear();
                    for (int rank = 0; rank < 3 && rank < (int)clusters.size(); ++rank) {
                        for (int site : clusters[rank].sites) {
                            int x = site % LX;
                            int y = (site / LX) % LY;
                            int z = site / LAYER_AREA;
                            res.top_cluster_particles.push_back({rank + 1, clusters[rank].mass, clusters[rank].rg, x, y, z});
                        }
                    }
                }
            }
        }

        // RMS displacement sampling
        bool record_rms = false;
        if (step < 50) record_rms = true;
        else if (step < 500 && step % 10 == 0) record_rms = true;
        else if (step < 5000 && step % 50 == 0) record_rms = true;
        else if (step < 50000 && step % 500 == 0) record_rms = true;
        else if (step % 5000 == 0 || step == total_steps - 1) record_rms = true;

        if (record_rms) {
            res.sample_times.push_back(step + 1);

            double sum_sq_x[3] = {0.0, 0.0, 0.0};
            double sum_sq_y[3] = {0.0, 0.0, 0.0};
            double sum_sq_z[3] = {0.0, 0.0, 0.0};
            double sum_sq_tot[3] = {0.0, 0.0, 0.0};

            for (int i = 0; i < n_parts; ++i) {
                int p = ptype_arr[i];
                double dx = pux[i] - part_iux[i];
                double dy = puy[i] - part_iuy[i];
                double dz = puz[i] - part_iuz[i];
                sum_sq_x[p] += dx * dx;
                sum_sq_y[p] += dy * dy;
                sum_sq_z[p] += dz * dz;
                sum_sq_tot[p] += (dx * dx + dy * dy + dz * dz);
            }

            for (int p = 0; p < 3; ++p) {
                double cnt = std::max(1, n_parts_type[p]);
                res.rms_part_x[p].push_back(std::sqrt(sum_sq_x[p] / cnt));
                res.rms_part_y[p].push_back(std::sqrt(sum_sq_y[p] / cnt));
                res.rms_part_z[p].push_back(std::sqrt(sum_sq_z[p] / cnt));
                res.rms_part_tot[p].push_back(std::sqrt(sum_sq_tot[p] / cnt));

                res.rms_cm_x[p].push_back(std::abs(cm_cum_dx[p]));
                res.rms_cm_y[p].push_back(std::abs(cm_cum_dy[p]));
                res.rms_cm_z[p].push_back(std::abs(cm_cum_dz[p]));
                res.rms_cm_tot[p].push_back(std::sqrt(cm_cum_dx[p]*cm_cum_dx[p] + cm_cum_dy[p]*cm_cum_dy[p] + cm_cum_dz[p]*cm_cum_dz[p]));
            }

            res.rms_cm_tot_x.push_back(std::abs(cm_cum_tot_dx));
            res.rms_cm_tot_y.push_back(std::abs(cm_cum_tot_dy));
            res.rms_cm_tot_z.push_back(std::abs(cm_cum_tot_dz));
            res.rms_cm_tot_all.push_back(std::sqrt(cm_cum_tot_dx*cm_cum_tot_dx + cm_cum_tot_dy*cm_cum_tot_dy + cm_cum_tot_dz*cm_cum_tot_dz));
        }

        // Animation frame recording
        if (record_anim && ((step % anim_interval == 0) || step == total_steps - 1)) {
            Snapshot snap;
            snap.step = step;
            snap.parts.reserve(n_parts);
            for (int i = 0; i < n_parts; ++i) {
                int s = ps[i];
                snap.parts.push_back({(int)ptype_arr[i], s % LX, (s / LX) % LY, (int)pz_arr[i]});
            }
            out_anim.push_back(snap);
        }
    }

    if (asymp_step_count > 0) {
        res.asymp_in_A = (double)asymp_in_cnt[0] / asymp_step_count;
        res.asymp_out_A = (double)asymp_out_cnt[0] / asymp_step_count;
        res.asymp_j_A = (res.asymp_in_A + res.asymp_out_A) * 0.5;

        res.asymp_in_B = (double)asymp_in_cnt[1] / asymp_step_count;
        res.asymp_out_B = (double)asymp_out_cnt[1] / asymp_step_count;
        res.asymp_j_B = (res.asymp_in_B + res.asymp_out_B) * 0.5;

        res.asymp_in_C = (double)asymp_in_cnt[2] / asymp_step_count;
        res.asymp_out_C = (double)asymp_out_cnt[2] / asymp_step_count;
        res.asymp_j_C = (res.asymp_in_C + res.asymp_out_C) * 0.5;

        res.asymp_in_tot = res.asymp_in_A + res.asymp_in_B + res.asymp_in_C;
        res.asymp_out_tot = res.asymp_out_A + res.asymp_out_B + res.asymp_out_C;
        res.asymp_j_tot = res.asymp_j_A + res.asymp_j_B + res.asymp_j_C;

        for (int z = 0; z < LZ; ++z) {
            res.dens_A[z] /= asymp_step_count;
            res.dens_B[z] /= asymp_step_count;
            res.dens_C[z] /= asymp_step_count;
            res.dens_tot[z] /= asymp_step_count;
        }
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    res.run_time_sec = std::chrono::duration<double>(t_end - t_start).count();
    return res;
}

int main(int argc, char* argv[]) {
    int total_steps = 1000000;
    int n_samples = 20;
    double T_TEMP = 1.0;
    std::string out_dir = "results_field_T1.00";
    double Ez = 0.0;

    if (argc > 1) total_steps = std::atoi(argv[1]);
    if (argc > 2) n_samples = std::atoi(argv[2]);
    if (argc > 3) T_TEMP = std::atof(argv[3]);
    if (argc > 4) out_dir = argv[4];
    if (argc > 5) Ez = std::atof(argv[5]);

    init_topology();
    int asymp_start = (int)(total_steps * 0.8);

    std::cout << "===================================================================\n";
    std::cout << " Blood Flow Model 51 (Single Component A): Lx=30, Ly=30, Lz=100 (90,000 sites)\n";
    std::cout << " Volume Fractions: v_A = 0.45, v_B = 0.00, v_C = 0.00, v_D = 0.55\n";
    std::cout << " Intra Repulsions: e_AA = 0.0, e_BB = 0.0, e_CC = 0.0\n";
    std::cout << " Inter Attractions: e_AB = 0.0, e_BC = 0.0, e_AC = 0.0\n";
    std::cout << " Plasma Interface: e_AD = 3.0, e_BD = 0.0, e_CD = 0.0, e_DD = 0.0\n";
    std::cout << " Driving Field: Ez = " << Ez << " (deltaE = deltaV - Ez * deltaz)\n";
    std::cout << " Temperature T = " << T_TEMP << " | Steps: " << total_steps << " | Samples: " << n_samples << "\n";
    std::cout << " Output Dir: " << out_dir << " | Available Threads: " << omp_get_max_threads() << "\n";
    std::cout << "===================================================================\n";

    std::string mkdir_cmd = "mkdir -p " + out_dir;
    int sys_ret = system(mkdir_cmd.c_str());
    (void)sys_ret;

    std::vector<SimResult> all_results(n_samples);
    std::vector<Snapshot> anim_frames;
    std::vector<ClusterParticle> top_cluster_particles_s1;

    std::cout << "Starting " << n_samples << " independent Monte Carlo samples with OpenMP...\n" << std::flush;
    int completed_runs = 0;

    #pragma omp parallel for schedule(dynamic)
    for (int s_idx = 0; s_idx < n_samples; ++s_idx) {
        uint64_t seed = 918273ULL + (uint64_t)s_idx * 1000003ULL + (uint64_t)(T_TEMP * 1000.0);

        bool do_anim = (s_idx == 0);
        std::vector<Snapshot> local_anim;

        SimResult r = run_simulation(Ez, T_TEMP, s_idx + 1, seed, total_steps, asymp_start, do_anim, local_anim);
        all_results[s_idx] = r;

        if (do_anim) {
            #pragma omp critical
            {
                anim_frames = local_anim;
                top_cluster_particles_s1 = r.top_cluster_particles;
            }
        }

        #pragma omp critical
        {
            completed_runs++;
            double pct = 100.0 * completed_runs / n_samples;
            std::cout << "  [Progress: " << std::fixed << std::setprecision(1) << pct << "%] Completed sample "
                      << (s_idx + 1) << " in " << r.run_time_sec << " s\n" << std::flush;
        }
    }

    std::cout << "\nAll runs completed! Writing output CSV tables to " << out_dir << "/ ...\n";

    // 1. Flux vs time
    std::ofstream f_flux(out_dir + "/flux_vs_time.csv");
    f_flux << "step,Ez,sample,in_A,out_A,in_B,out_B,in_C,out_C,in_tot,out_tot\n";
    for (const auto& r : all_results) {
        for (size_t i = 0; i < r.flux_bins.size(); ++i) {
            f_flux << r.flux_bins[i] << "," << r.Ez << "," << r.sample_id << ","
                   << r.in_flux_A[i] << "," << r.out_flux_A[i] << ","
                   << r.in_flux_B[i] << "," << r.out_flux_B[i] << ","
                   << r.in_flux_C[i] << "," << r.out_flux_C[i] << ","
                   << r.in_flux_tot[i] << "," << r.out_flux_tot[i] << "\n";
        }
    }
    f_flux.close();

    // 2. Asymptotic flux
    std::ofstream f_asymp(out_dir + "/asymptotic_flux.csv");
    f_asymp << "Ez,sample,in_A,out_A,net_A,in_B,out_B,net_B,in_C,out_C,net_C,in_tot,out_tot,net_tot\n";
    for (const auto& r : all_results) {
        f_asymp << r.Ez << "," << r.sample_id << ","
                << r.asymp_in_A << "," << r.asymp_out_A << "," << r.asymp_j_A << ","
                << r.asymp_in_B << "," << r.asymp_out_B << "," << r.asymp_j_B << ","
                << r.asymp_in_C << "," << r.asymp_out_C << "," << r.asymp_j_C << ","
                << r.asymp_in_tot << "," << r.asymp_out_tot << "," << r.asymp_j_tot << "\n";
    }
    f_asymp.close();

    // 3. Density profiles
    std::ofstream f_dens(out_dir + "/density_profiles.csv");
    f_dens << "z,Ez,sample,rho_A,rho_B,rho_C,rho_tot,rho_t1,rho_tmid,rho_tfinal\n";
    for (const auto& r : all_results) {
        for (int z = 0; z < LZ; ++z) {
            f_dens << (z + 1) << "," << r.Ez << "," << r.sample_id << ","
                   << r.dens_A[z] << "," << r.dens_B[z] << "," << r.dens_C[z] << "," << r.dens_tot[z] << ","
                   << r.dens_t1_A[z] << "," << r.dens_tmid_A[z] << "," << r.dens_tfinal_A[z] << "\n";
        }
    }
    f_dens.close();

    // 4. RMS Displacements
    std::ofstream f_rms(out_dir + "/rms_displacements.csv");
    f_rms << "step,Ez,sample,rms_A_x,rms_A_y,rms_A_z,rms_A_tot,rms_B_x,rms_B_y,rms_B_z,rms_B_tot,rms_C_x,rms_C_y,rms_C_z,rms_C_tot,cm_A_x,cm_A_y,cm_A_z,cm_A_tot,cm_tot_x,cm_tot_y,cm_tot_z,cm_tot_all\n";
    for (const auto& r : all_results) {
        for (size_t i = 0; i < r.sample_times.size(); ++i) {
            f_rms << r.sample_times[i] << "," << r.Ez << "," << r.sample_id << ","
                  << r.rms_part_x[0][i] << "," << r.rms_part_y[0][i] << "," << r.rms_part_z[0][i] << "," << r.rms_part_tot[0][i] << ","
                  << r.rms_part_x[1][i] << "," << r.rms_part_y[1][i] << "," << r.rms_part_z[1][i] << "," << r.rms_part_tot[1][i] << ","
                  << r.rms_part_x[2][i] << "," << r.rms_part_y[2][i] << "," << r.rms_part_z[2][i] << "," << r.rms_part_tot[2][i] << ","
                  << r.rms_cm_x[0][i] << "," << r.rms_cm_y[0][i] << "," << r.rms_cm_z[0][i] << "," << r.rms_cm_tot[0][i] << ","
                  << r.rms_cm_tot_x[i] << "," << r.rms_cm_tot_y[i] << "," << r.rms_cm_tot_z[i] << "," << r.rms_cm_tot_all[i] << "\n";
        }
    }
    f_rms.close();

    // 5. Cluster Summary
    std::ofstream f_csum(out_dir + "/cluster_summary.csv");
    f_csum << "Ez,sample,step,num_clusters,avg_mass,top1_m,top1_rg,top2_m,top2_rg,top3_m,top3_rg\n";
    for (const auto& r : all_results) {
        for (const auto& cs : r.cluster_samples) {
            f_csum << r.Ez << "," << r.sample_id << "," << cs.step << ","
                   << cs.num_clusters << "," << cs.avg_mass << ","
                   << cs.top[0].mass << "," << cs.top[0].rg << ","
                   << cs.top[1].mass << "," << cs.top[1].rg << ","
                   << cs.top[2].mass << "," << cs.top[2].rg << "\n";
        }
    }
    f_csum.close();

    // 6. Cluster All (for scaling / fractal dimension fitting)
    std::ofstream f_call(out_dir + "/cluster_all.csv");
    f_call << "Ez,sample,step,rank,mass,rg\n";
    for (const auto& r : all_results) {
        for (const auto& cs : r.cluster_samples) {
            for (size_t rank = 0; rank < cs.all_clusters.size(); ++rank) {
                f_call << r.Ez << "," << r.sample_id << "," << cs.step << ","
                       << (rank + 1) << "," << cs.all_clusters[rank].mass << "," << cs.all_clusters[rank].rg << "\n";
            }
        }
    }
    f_call.close();

    // 7. Top Cluster Snapshot Coordinates for Sample 1
    std::ofstream f_tsnap(out_dir + "/top_clusters_snapshot.csv");
    f_tsnap << "Ez,rank,mass,rg,x,y,z\n";
    for (const auto& cp : top_cluster_particles_s1) {
        f_tsnap << Ez << "," << cp.rank << "," << cp.mass << "," << cp.rg << ","
                << cp.x << "," << cp.y << "," << (cp.z + 1) << "\n"; // 1-based z coordinate
    }
    f_tsnap.close();

    // 8. Animation frames (Sample 1)
    if (!anim_frames.empty()) {
        std::ofstream f_anim(out_dir + "/anim_frames.csv");
        f_anim << "frame,step,type,x,y,z\n";
        for (size_t fr = 0; fr < anim_frames.size(); ++fr) {
            for (const auto& p : anim_frames[fr].parts) {
                f_anim << fr << "," << anim_frames[fr].step << "," << p.type << ","
                       << p.x << "," << p.y << "," << (p.z + 1) << "\n";
            }
        }
        f_anim.close();
    }

    // 9. Simulation wall time
    double total_sim_time = 0.0;
    for (const auto& r : all_results) total_sim_time += r.run_time_sec;
    std::ofstream f_time(out_dir + "/sim_time.txt");
    f_time << total_sim_time << "\n";
    f_time.close();

    std::cout << "Done writing CSV files in " << out_dir << "/\n";
    return 0;
}
