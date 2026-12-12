#include <cmath>
#include <hls_stream.h>
#include <ap_int.h>

#define Q 9
#define MAX_NX 512
#define MAX_NY 160
#define MAX_CELLS (MAX_NX * MAX_NY) // 81,920 cells

// 23bit (2^23 = 8388608.0f -> [-0.0625, +0.0625), U0 <= 0.11f)
constexpr float DELTA_SCALE     = 8388608.0f;
constexpr float INV_DELTA_SCALE = 1.0f / 8388608.0f;

typedef ap_uint<180> Cell180;
typedef ap_uint<360> Cell360;

struct SampleQ {
    float f[Q];
};

struct VelPack {
    float ux;
    float uy;
    ap_uint<1> is_cyl; 
};

// Deploying equilibrium components df_q = f_q - w_q from URAM (20bit -> 23bit scale)
inline SampleQ unpack_sample_180(const Cell180& raw_data) {
#pragma HLS INLINE
    SampleQ pack;
#pragma HLS ARRAY_PARTITION variable=pack.f complete

    for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
        ap_int<20> bits = raw_data.range((q + 1) * 20 - 1, q * 20);
        pack.f[q] = (float)bits * INV_DELTA_SCALE;
    }
    return pack;
}

// Storing equilibrium component df_q = f_q - w_q into URAM
inline Cell180 pack_sample_180(const SampleQ& pack) {
#pragma HLS INLINE
    ap_uint<20> b[Q];
#pragma HLS ARRAY_PARTITION variable=b complete

    for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
        float df = pack.f[q];
        float scaled = df * DELTA_SCALE + (df >= 0.0f ? 0.5f : -0.5f);
        if (scaled > 524287.0f)  scaled = 524287.0f;
        if (scaled < -524288.0f) scaled = -524288.0f;
        ap_int<20> s_bits = (ap_int<20>)scaled;
        b[q] = s_bits.range(19, 0);
    }
    return (b[8], b[7], b[6], b[5], b[4], b[3], b[2], b[1], b[0]);
}

inline void update_velocity_newton(
    float local_rho, float& local_ux, float& local_uy
) {
#pragma HLS INLINE
    if (local_rho > 1e-6f) {
        float inv_rho = 1.0f / local_rho;
#pragma HLS DEPENDENCE variable=inv_rho inter false
        local_ux *= inv_rho;
        local_uy *= inv_rho;
    } else {
        local_ux = 0.0f;
        local_uy = 0.0f;
    }
}

void uram_io_process(
    Cell360               F_uram[MAX_CELLS / 2],            // 50 URAMs
    hls::stream<SampleQ>& stream_next_row,
    hls::stream<SampleQ>& stream_out,
    int                   Nx, 
    int                   Ny, 
    int                   last_row_offset
) {
    static Cell360 row0_backup[MAX_NX / 2];   // 5 BRAMs
    int prime_offsets[2] = { last_row_offset, 0 };
    int half_Nx = Nx >> 1;

    prime_rows: for (int r = 0; r < 2; ++r) {
        int base_pack_idx = prime_offsets[r] >> 1;
        for (int hx = 0; hx < half_Nx; ++hx) {
#pragma HLS PIPELINE II=2
            Cell360 raw360 = F_uram[base_pack_idx + hx];
            if (r == 1) {
                row0_backup[hx] = raw360;
            }
            stream_next_row.write(unpack_sample_180(raw360.range(179, 0)));
            stream_next_row.write(unpack_sample_180(raw360.range(359, 180)));
        }
    }

    int next_base_idx = Nx;
    int write_pack_base = 0;

    main_y_io_loop: for (int y = 0; y < Ny; ++y) {
        bool is_wrap_row0 = (y == Ny - 1);
        int read_pack_base = next_base_idx >> 1;

        read_row_loop: for (int hx = 0; hx < half_Nx; ++hx) {
#pragma HLS PIPELINE II=2
            Cell360 raw360 = is_wrap_row0 ? row0_backup[hx] : F_uram[read_pack_base + hx];
            stream_next_row.write(unpack_sample_180(raw360.range(179, 0)));
            stream_next_row.write(unpack_sample_180(raw360.range(359, 180)));
        }

        write_row_loop: for (int hx = 0; hx < half_Nx; ++hx) {
#pragma HLS PIPELINE II=2
            Cell180 c0 = pack_sample_180(stream_out.read());
            Cell180 c1 = pack_sample_180(stream_out.read());
            F_uram[write_pack_base + hx] = (c1, c0);
        }

        next_base_idx   += Nx;
        write_pack_base += half_Nx;
    }
}

void compute_process(
    hls::stream<SampleQ>& stream_next_row,
    hls::stream<SampleQ>& stream_out,
    hls::stream<VelPack>& stream_vel_out,
    const ap_uint<1>      local_cyl[MAX_NY][MAX_NX],
    const float           inflow_df[Q],
    int                   Nx, 
    int                   Ny, 
    float                 omega,
    bool                  write_vorticity
) {
#pragma HLS ARRAY_PARTITION variable=inflow_df complete
#pragma HLS ARRAY_PARTITION variable=local_cyl cyclic factor=2 dim=2

    static const float local_w[Q] = {
        4.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f,
        1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f
    };
    static const int local_cx[Q] = {0,  1,  0, -1,  0,  1, -1, -1,  1};
    static const int local_cy[Q] = {0,  0,  1,  0, -1,  1,  1, -1, -1};

    float line_buf[3][Q][MAX_NX];
#pragma HLS ARRAY_PARTITION variable=line_buf complete dim=1
#pragma HLS ARRAY_PARTITION variable=line_buf complete dim=2
#pragma HLS BIND_STORAGE variable=line_buf type=ram_2p impl=bram

    load_prime_prev: for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=1
        SampleQ p = stream_next_row.read();
        for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
            line_buf[0][q][x] = p.f[q];
        }
    }

    load_prime_curr: for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=1
        SampleQ c = stream_next_row.read();
        for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
            line_buf[1][q][x] = c.f[q];
        }
    }

    int idx_prev = 0;
    int idx_curr = 1;
    int idx_next = 2;

    main_y_loop_comp: for (int y = 0; y < Ny; ++y) {
        SampleQ first_n = stream_next_row.read();
        for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
            line_buf[idx_next][q][0] = first_n.f[q];
        }

        float prev_f_cell[Q];
#pragma HLS ARRAY_PARTITION variable=prev_f_cell complete

        main_x_streaming_loop: for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=2

            if (x < Nx - 1) {
                SampleQ n = stream_next_row.read();
                for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                    line_buf[idx_next][q][x + 1] = n.f[q];
                }
            }

            ap_uint<1> is_cylinder = local_cyl[y][x];
            float f_cell[Q];
#pragma HLS ARRAY_PARTITION variable=f_cell complete

            gather_streaming: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                int src_x = x - local_cx[q];
                if (src_x < 0) src_x = 0;
                if (src_x >= Nx) src_x = Nx - 1;

                if (local_cy[q] == 0) {
                    f_cell[q] = line_buf[idx_curr][q][src_x];
                } else if (local_cy[q] == 1) {
                    f_cell[q] = line_buf[idx_prev][q][src_x];
                } else {
                    f_cell[q] = line_buf[idx_next][q][src_x];
                }
            }

            if (x == 0) {
                inflow_loop: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                    f_cell[q] = inflow_df[q];
                }
            } else if (x == Nx - 1) {
                outflow_loop: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                    f_cell[q] = prev_f_cell[q];
                }
            }

            save_prev_f: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                prev_f_cell[q] = f_cell[q];
            }

            SampleQ out_pack;
#pragma HLS ARRAY_PARTITION variable=out_pack.f complete
            float delta_rho = 0.0f;
            float local_ux  = 0.0f;
            float local_uy  = 0.0f;

            if (is_cylinder) {
                out_pack.f[0] = f_cell[0];
                out_pack.f[1] = f_cell[3];
                out_pack.f[2] = f_cell[4];
                out_pack.f[3] = f_cell[1];
                out_pack.f[4] = f_cell[2];
                out_pack.f[5] = f_cell[7];
                out_pack.f[6] = f_cell[8];
                out_pack.f[7] = f_cell[5];
                out_pack.f[8] = f_cell[6];
            } else {
                macro_calc: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                    delta_rho += f_cell[q];
                    local_ux  += f_cell[q] * (float)local_cx[q];
                    local_uy  += f_cell[q] * (float)local_cy[q];
                }

                float local_rho = 1.0f + delta_rho;
                update_velocity_newton(local_rho, local_ux, local_uy);

                float u2 = local_ux * local_ux + local_uy * local_uy;
                collision_calc: for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                    float cu = (float)local_cx[q] * local_ux + (float)local_cy[q] * local_uy;

                    float u_term = 3.0f * cu + 4.5f * cu * cu - 1.5f * u2;
                    float dfeq   = local_w[q] * (delta_rho + local_rho * u_term);
                    out_pack.f[q] = f_cell[q] - omega * (f_cell[q] - dfeq);
                }
            }

            if (write_vorticity) {
                VelPack vel;
                vel.ux = local_ux;
                vel.uy = local_uy;
                vel.is_cyl = is_cylinder;
                stream_vel_out.write(vel);
            }

            stream_out.write(out_pack);
        }

        int tmp_idx = idx_prev;
        idx_prev = idx_curr;
        idx_curr = idx_next;
        idx_next = tmp_idx;
    }
}

void write_vorticity_rgba_process(
    ap_uint<32>*          rgba_out,
    hls::stream<VelPack>& stream_vel_out,
    const ap_uint<32>     local_lut[1024],
    int                   Nx, 
    int                   Ny,
    bool                  write_vorticity
) {
    if (!write_vorticity) return;

    float ux_buf[3][MAX_NX];
    float uy_buf[3][MAX_NX];
    float vort_buf[3][MAX_NX];
    ap_uint<1> cyl_buf[3][MAX_NX];
#pragma HLS ARRAY_PARTITION variable=ux_buf complete dim=1
#pragma HLS ARRAY_PARTITION variable=uy_buf complete dim=1
#pragma HLS ARRAY_PARTITION variable=vort_buf complete dim=1
#pragma HLS ARRAY_PARTITION variable=cyl_buf complete dim=1
#pragma HLS BIND_STORAGE variable=ux_buf   type=ram_2p impl=lutram
#pragma HLS BIND_STORAGE variable=uy_buf   type=ram_2p impl=lutram
#pragma HLS BIND_STORAGE variable=vort_buf type=ram_2p impl=lutram
#pragma HLS BIND_STORAGE variable=cyl_buf type=ram_2p impl=lutram

    float v_win[3][3];
    ap_uint<1> c_win[3][3];
#pragma HLS ARRAY_PARTITION variable=v_win complete dim=0
#pragma HLS ARRAY_PARTITION variable=c_win complete dim=0

    static const float inv_w_lut[17] = {
    0.0f,
    1.0f / 1.0f,  1.0f / 2.0f,  1.0f / 3.0f,  1.0f / 4.0f,
    1.0f / 5.0f,  1.0f / 6.0f,  1.0f / 7.0f,  1.0f / 8.0f,
    1.0f / 9.0f,  1.0f / 10.0f, 1.0f / 11.0f, 1.0f / 12.0f,
    1.0f / 13.0f, 1.0f / 14.0f, 1.0f / 15.0f, 1.0f / 16.0f
    };
#pragma HLS ARRAY_PARTITION variable=inv_w_lut complete

    const float noise_thresh = 0.00005f;
    const float wmax         = 0.035f;
    const float scale_w      = 1023.0f / (wmax - noise_thresh);
    const ap_uint<32> bg_color = local_lut[0];

    int u_prev = 0, u_curr = 1, u_next = 2;
    int v_prev = 0, v_curr = 1, v_next = 2;

    prime_vel_y: for (int r = 0; r < 2; ++r) {
        for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=1
        VelPack v = stream_vel_out.read();
        ux_buf[r][x] = v.ux;
        uy_buf[r][x] = v.uy;
        cyl_buf[r][x] = v.is_cyl;
        vort_buf[r][x] = 0.0f;
        }
    }

    main_render_y: for (int y_out = 0; y_out < Ny; ++y_out) {
        int y_vel = y_out + 1;
        if (y_vel < Ny - 1) {
        VelPack v0 = stream_vel_out.read();
        ux_buf[u_next][0] = v0.ux; 
        uy_buf[u_next][0] = v0.uy; 
        cyl_buf[u_next][0] = v0.is_cyl;

        VelPack v1 = stream_vel_out.read();
        ux_buf[u_next][1] = v1.ux; 
        uy_buf[u_next][1] = v1.uy; 
        cyl_buf[u_next][1] = v1.is_cyl;
        }

        for (int wy = 0; wy < 3; ++wy) {
#pragma HLS UNROLL
            for (int wx = 0; wx < 3; ++wx) {
#pragma HLS UNROLL
                v_win[wy][wx] = 0.0f;
                c_win[wy][wx] = 0;
            }
        }

        int row_out_base = y_out * Nx;

        main_render_x: for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=4
#pragma HLS DEPENDENCE variable=ux_buf   inter false
#pragma HLS DEPENDENCE variable=uy_buf   inter false
#pragma HLS DEPENDENCE variable=vort_buf inter false
#pragma HLS DEPENDENCE variable=cyl_buf  inter false

            float new_vort = 0.0f;
            ap_uint<1> new_cyl = 0;

            if (y_vel < Ny - 1) {
                if (x < Nx - 2) {
                    VelPack vn = stream_vel_out.read();
                    ux_buf[u_next][x + 2] = vn.ux;
                    uy_buf[u_next][x + 2] = vn.uy;
                    cyl_buf[u_next][x + 2] = vn.is_cyl;
                }

                if (x >= 1 && x < Nx - 1) {
                    float dvydx = (uy_buf[u_curr][x + 1] - uy_buf[u_curr][x - 1]) * 0.5f;
                    float duxdy = (ux_buf[u_next][x]     - ux_buf[u_prev][x])     * 0.5f;
                    new_vort = (dvydx - duxdy) * 5.0f;
                }
                new_cyl = cyl_buf[u_next][x];
            }
            vort_buf[v_next][x] = new_vort;

            for (int wy = 0; wy < 3; ++wy) {
#pragma HLS UNROLL
                v_win[wy][0] = v_win[wy][1]; 
                v_win[wy][1] = v_win[wy][2];
                c_win[wy][0] = c_win[wy][1]; 
                c_win[wy][1] = c_win[wy][2];
            }
            v_win[0][2] = vort_buf[v_prev][x];
            v_win[1][2] = vort_buf[v_curr][x];
            v_win[2][2] = new_vort;

            c_win[0][2] = cyl_buf[u_prev][x];
            c_win[1][2] = cyl_buf[u_curr][x];
            c_win[2][2] = new_cyl;

            if (x >= 1) {
                int         x_draw    = x - 1;
                ap_uint<32> out_pixel = bg_color;

                if (y_out >= 2 && y_out < Ny - 2 && x_draw >= 2 && x_draw < Nx - 2 && !c_win[1][1]) {
                    const float k_w[3][3] = {{1.0f, 2.0f, 1.0f}, {2.0f, 4.0f, 2.0f}, {1.0f, 2.0f, 1.0f}};
                    const int   k_w_int[3][3] = {{1, 2, 1}, {2, 4, 2}, {1, 2, 1}};

                    int   w_sum = 0;
                    float val_sum = 0.0f;

                    for (int ky = 0; ky < 3; ++ky) {
#pragma HLS UNROLL
                        for (int kx = 0; kx < 3; ++kx) {
#pragma HLS UNROLL
                            if (!c_win[ky][kx]) {
                                val_sum += k_w[ky][kx] * v_win[ky][kx];
                                w_sum   += k_w_int[ky][kx];
                            }
                        }
                    }

                    float w_smooth = val_sum * inv_w_lut[w_sum];
#pragma HLS BIND_OP variable=w_smooth op=fmul impl=maxdsp latency=3

                    float w_clean  = fabsf(w_smooth) - noise_thresh;
                    if (w_clean > 0.0f) {
                        float scaled_ci = w_clean * scale_w;
#pragma HLS BIND_OP variable=scaled_ci op=fmul impl=maxdsp latency=3

                        int ci = (int)scaled_ci;
                        if (ci > 1023) ci = 1023;
                        out_pixel = local_lut[ci];
                    }
                }

                rgba_out[row_out_base + x_draw] = out_pixel;
            }
        }

        rgba_out[row_out_base + (Nx - 1)] = bg_color;

        if (y_vel < Ny - 1) {
            int tmp_u = u_prev; 
            u_prev    = u_curr; 
            u_curr    = u_next; 
            u_next    = tmp_u;
        }
        int tmp_v = v_prev; 
        v_prev = v_curr; 
        v_curr = v_next; 
        v_next = tmp_v;
    }
}

void lbm_single_step_uram_dataflow(
    Cell360           F_uram[MAX_CELLS / 2],
    ap_uint<32>*      rgba_out,
    const ap_uint<1>  local_cyl[MAX_NY][MAX_NX],
    const ap_uint<32> local_lut[1024],
    const float       inflow_df[Q],
    int               Nx, 
    int               Ny, 
    int               last_row_offset, 
    float             omega,
    bool              write_vorticity
) {
#pragma HLS DATAFLOW

    hls::stream<SampleQ> stream_next_row("stream_next_row");
    hls::stream<SampleQ> stream_out("stream_out");
    hls::stream<VelPack> stream_vel_out("stream_vel_out");

#pragma HLS STREAM variable=stream_next_row depth=64
#pragma HLS STREAM variable=stream_out      depth=512
#pragma HLS STREAM variable=stream_vel_out  depth=32

#pragma HLS BIND_STORAGE variable=stream_next_row type=fifo impl=bram
#pragma HLS BIND_STORAGE variable=stream_out      type=fifo impl=bram
#pragma HLS BIND_STORAGE variable=stream_vel_out  type=fifo impl=srl

    uram_io_process(
        F_uram, stream_next_row, 
        stream_out, 
        Nx, 
        Ny, 
        last_row_offset
    );

    compute_process(
        stream_next_row, 
        stream_out, 
        stream_vel_out, 
        local_cyl, 
        inflow_df, 
        Nx, 
        Ny, 
        omega, 
        write_vorticity
    );

    write_vorticity_rgba_process(
        rgba_out, 
        stream_vel_out, 
        local_lut, 
        Nx, 
        Ny, 
        write_vorticity
    );
}

extern "C" {

void lbm_step_kernel_linebuffer(
    const ap_uint<256>* F_init,
    ap_uint<32>*        rgba_out,
    const unsigned char* cylinder,
    const ap_uint<32>*   color_lut_in,
    int                  Nx, 
    int                  Ny, 
    float                tau, 
    float                U0, 
    float                rho0,
    int                  num_steps, 
    int                  init_mode
) {
#pragma HLS INTERFACE m_axi port=F_init       offset=slave bundle=gmem_init max_read_burst_length=64  port_width=256 depth=81920
#pragma HLS INTERFACE m_axi port=rgba_out     offset=slave bundle=gmem_vort max_write_burst_length=64 depth=81920
#pragma HLS INTERFACE m_axi port=cylinder     offset=slave bundle=gmem_aux  max_read_burst_length=32  depth=81920
#pragma HLS INTERFACE m_axi port=color_lut_in offset=slave bundle=gmem_aux  max_read_burst_length=32  depth=1024

#pragma HLS INTERFACE s_axilite port=Nx
#pragma HLS INTERFACE s_axilite port=Ny
#pragma HLS INTERFACE s_axilite port=tau
#pragma HLS INTERFACE s_axilite port=U0
#pragma HLS INTERFACE s_axilite port=rho0
#pragma HLS INTERFACE s_axilite port=num_steps
#pragma HLS INTERFACE s_axilite port=init_mode
#pragma HLS INTERFACE s_axilite port=return

    static Cell360 F_uram_A[MAX_CELLS / 2];
#pragma HLS BIND_STORAGE variable=F_uram_A type=ram_2p impl=uram latency=3
#pragma HLS STREAM off   variable=F_uram_A

    static ap_uint<1>  local_cyl[MAX_NY][MAX_NX];
    static ap_uint<32> local_lut[1024];
#pragma HLS BIND_STORAGE variable=local_cyl type=ram_2p impl=lutram
#pragma HLS BIND_STORAGE variable=local_lut type=ram_1p impl=lutram

// static equilibrium (w[q] * 2^20) constant table at rho0 = 1.0f 
    static const ap_int<20> base_20bit[Q] = {
        466034, 
        116508, 116508, 116508, 116508, 
        29127, 29127, 29127, 29127
    };
#pragma HLS ARRAY_PARTITION variable=base_20bit complete

    if (init_mode != 0) {
        int half_cells = (Nx * Ny) >> 1;

        load_init_f: for (int i = 0; i < half_cells; ++i) {
#pragma HLS PIPELINE II=2
            Cell180 raw0 = F_init[2 * i].range(179, 0);
            Cell180 raw1 = F_init[2 * i + 1].range(179, 0);

            ap_uint<20> b0[Q];
            ap_uint<20> b1[Q];
#pragma HLS ARRAY_PARTITION variable=b0 complete
#pragma HLS ARRAY_PARTITION variable=b1 complete

            for (int q = 0; q < Q; ++q) {
#pragma HLS UNROLL
                ap_int<21> diff0 = (ap_int<21>)raw0.range((q + 1) * 20 - 1, q * 20) - base_20bit[q];
                ap_int<21> diff1 = (ap_int<21>)raw1.range((q + 1) * 20 - 1, q * 20) - base_20bit[q];
                // 2^20 -> 2^23 
                ap_int<20> s0 = (ap_int<20>)(diff0 << 3);
                ap_int<20> s1 = (ap_int<20>)(diff1 << 3);

                b0[q] = s0.range(19, 0);
                b1[q] = s1.range(19, 0);
            }

            F_uram_A[i] = (
                (b1[8], b1[7], b1[6], b1[5], b1[4], b1[3], b1[2], b1[1], b1[0]),
                (b0[8], b0[7], b0[6], b0[5], b0[4], b0[3], b0[2], b0[1], b0[0])
            );
        }

        int cyl_base = 0;
        cache_cyl_y: for (int y = 0; y < Ny; ++y) {
            cache_cyl_x: for (int x = 0; x < Nx; ++x) {
#pragma HLS PIPELINE II=1
                local_cyl[y][x] = (cylinder[cyl_base + x] != 0) ? 1 : 0;
            }
            cyl_base += Nx;
        }

        load_lut: for (int i = 0; i < 1024; ++i) {
#pragma HLS PIPELINE II=1
            local_lut[i] = color_lut_in[i];
        }
    }

    const float omega         = 1.0f / tau;
    const int last_row_offset = (Ny - 1) * Nx;

    static const float local_w[Q] = {
        4.0f/9.0f, 
        1.0f/9.0f,  1.0f/9.0f,  1.0f/9.0f,  1.0f/9.0f,
        1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f
    };
    static const int local_cx[Q] = {0,  1,  0, -1,  0,  1, -1, -1,  1};

    float inflow_df[Q];
#pragma HLS ARRAY_PARTITION variable=inflow_df complete
    // calculate perturbed components (feq_in - w[q]) in advanced
    const float u2_in = U0 * U0;
    precalc_inflow: for (int q = 0; q < Q; ++q) {
#pragma HLS PIPELINE II=1
        float cu_in = (float)local_cx[q] * U0;
        inflow_df[q] = local_w[q] * (3.0f * cu_in + 4.5f * cu_in * cu_in - 1.5f * u2_in);
    }

    multi_step_loop: for (int s = 0; s < num_steps; ++s) {
#pragma HLS LOOP_TRIPCOUNT min=1 max=50 avg=10
        bool is_last_step = (s == num_steps - 1);

        lbm_single_step_uram_dataflow(
            F_uram_A, 
            rgba_out, 
            local_cyl, 
            local_lut, 
            inflow_df,
            Nx, 
            Ny, 
            last_row_offset, 
            omega, is_last_step
        );
    }
}

} // extern "C"
