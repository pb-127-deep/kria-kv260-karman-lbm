#include <cmath>
#include <random>
#include <iostream>
#include <fstream>
#include <cstring>
#include <string>
#include <vector>
#include <iomanip>
#include <opencv2/opencv.hpp>
#include <thread>
#include <atomic>
#include <mutex>
#include <cstdlib>
#include <chrono>
#include <cstdint>
#include <algorithm>

// XRT native C++ API header
#include "experimental/xrt_device.h"
#include "experimental/xrt_kernel.h"
#include "experimental/xrt_bo.h"

enum class ExecutionMode {
    CPU,
    FPGA
};

static const int Q = 9;

struct alignas(64) SampleQ {
    float f[Q];
    float padding[7];
};

struct alignas(32) PackedSampleQ256 {
    uint64_t word[4]; // 256bit (lower 180bit to store 20bit×9)
};

inline PackedSampleQ256 pack_sample_q_256(const SampleQ& s) {
    PackedSampleQ256 out = {{0, 0, 0, 0}};
    for (int q = 0; q < Q; ++q) {
        float scaled = s.f[q] * 1048576.0f + 0.5f;
        if (scaled > 1048575.0f) scaled = 1048575.0f;
        if (scaled < 0.0f)       scaled = 0.0f;
        uint64_t bits = ((uint64_t)scaled) & 0xFFFFFULL;

        int bit_pos = q * 20;
        int w_idx = bit_pos / 64;
        int offset = bit_pos % 64;

        out.word[w_idx] |= (bits << offset);
        if (offset + 20 > 64) {
            out.word[w_idx + 1] |= (bits >> (64 - offset));
        }
    }
    return out;
}

struct XRTContext {
    xrt::device device;
    xrt::kernel kernel_step;
    xrt::bo bo_F_init;
    xrt::bo bo_rgba_out;
    xrt::bo bo_cylinder;
    xrt::bo bo_color_lut;
    bool initialized = false;
};

struct LBM {
    int Nx, Ny;
    float rho0;
    float tau;
    int Nt;

    SampleQ* F;
    SampleQ* Ftmp;
    float* rho;
    float* ux;
    float* uy;
    float* vorticity;
    uint32_t* rgba_frame;
    unsigned char* cylinder;

    int cx[Q];
    int cy[Q];
    float w[Q];
};

inline int idx(int x, int y, int Nx) {
    return y * Nx + x;
}

void lbm_allocate(LBM &sim) {
    int Nx = sim.Nx; int Ny = sim.Ny; int cells = Nx * Ny;

    if (posix_memalign((void**)&sim.F,          4096, cells * sizeof(SampleQ))       != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.Ftmp,       4096, cells * sizeof(SampleQ))       != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.rho,        4096, cells * sizeof(float))         != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.ux,         4096, cells * sizeof(float))         != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.uy,         4096, cells * sizeof(float))         != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.vorticity,  4096, cells * sizeof(float))         != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.rgba_frame, 4096, cells * sizeof(uint32_t))      != 0) { throw std::bad_alloc(); }
    if (posix_memalign((void**)&sim.cylinder,   4096, cells * sizeof(unsigned char)) != 0) { throw std::bad_alloc(); }

    for (int i = 0; i < cells; ++i) {
        for (int q = 0; q < Q; ++q) {
            sim.F[i].f[q] = 1.0f;
            sim.Ftmp[i].f[q] = 1.0f;
        }
        sim.rho[i] = 0.0f;
        sim.ux[i] = 0.0f;
        sim.uy[i] = 0.0f;
        sim.vorticity[i] = 0.0f;
        sim.rgba_frame[i] = 0xFF1E0000;
        sim.cylinder[i] = 0;
    }
}

void lbm_free(LBM &sim) {
    free(sim.F); free(sim.Ftmp); free(sim.rho);
    free(sim.ux); free(sim.uy); free(sim.vorticity);
    free(sim.rgba_frame); free(sim.cylinder);
    sim.F = sim.Ftmp = nullptr;
    sim.rho = sim.ux = sim.uy = sim.vorticity = nullptr;
    sim.rgba_frame = nullptr;
    sim.cylinder = nullptr;
}

void lbm_init(LBM &sim) {
    int Nx = sim.Nx; int Ny = sim.Ny;
    int cx[Q] = {0,  1,  0, -1,  0,  1, -1, -1,  1};
    int cy[Q] = {0,  0,  1,  0, -1,  1,  1, -1, -1};
    float w[Q] = {4.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f, 1.0f/9.0f, 1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f, 1.0f/36.0f};
    for (int q = 0; q < Q; ++q) { sim.cx[q] = cx[q]; sim.cy[q] = cy[q]; sim.w[q] = w[q]; }

    lbm_allocate(sim);
    std::mt19937 rng(1); std::uniform_real_distribution<float> dist(0.0f, 1.0f);

    float U0_init = 0.025f;
    float u2_in = U0_init * U0_init;

    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            int id = idx(x, y, Nx);
            for (int q = 0; q < Q; ++q) {
                float cu_in = (float)sim.cx[q] * U0_init;
                float feq = sim.rho0 * sim.w[q] * (1.0f + 3.0f * cu_in + 4.5f * cu_in * cu_in - 1.5f * u2_in);
                sim.F[id].f[q] = feq + 0.001f * dist(rng);
            }
            sim.F[id].f[1] += 0.01f * std::cos(2.0f * (float)M_PI * x / Nx * 4.0f);
        }
    }

    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            int id = idx(x, y, Nx);
            float r = 0.0f;
            for (int q = 0; q < Q; ++q) { r += sim.F[id].f[q]; }
            sim.rho[id] = r;
            for (int q = 0; q < Q; ++q) { sim.F[id].f[q] *= sim.rho0 / r; }
        }
    }

    // Obstacle
    float cx0 = Nx / 6.0f;
    float cy0 = Ny / 2.0f;
    float r0  = Ny / 13.0f;
    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            float dx = x - cx0; float dy = y - cy0;
            if (dx*dx + dy*dy < r0*r0) { sim.cylinder[idx(x,y,Nx)] = 1; }
        }
    }
}

// (converting perterbed component df_q from 20bit into 23bit )
void lbm_convert_init_to_df_fpga(LBM &sim) {
    static const int32_t base_20bit[Q] = {
        466034, 116508, 116508, 116508, 116508, 29127, 29127, 29127, 29127
    };
    constexpr float INV_DELTA_SCALE = 1.0f / 8388608.0f;

    int Nx = sim.Nx;
    int Ny = sim.Ny;
    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            int id = idx(x, y, Nx);
            for (int q = 0; q < Q; ++q) {
                float scaled = sim.F[id].f[q] * 1048576.0f + 0.5f;
                if (scaled > 1048575.0f) scaled = 1048575.0f;
                if (scaled < 0.0f)       scaled = 0.0f;
                int32_t raw_bits = static_cast<int32_t>(scaled) & 0xFFFFF;
                int32_t diff = raw_bits - base_20bit[q];
                // ap_int<20>(diff << 3) 
                int32_t s_bits = ((diff << 3) << 12) >> 12;
                sim.F[id].f[q] = static_cast<float>(s_bits) * INV_DELTA_SCALE;
            }
        }
    }
}

// FPGA pack_sample_180 + unpack_sample_180 
inline float quantize_df_fpga(float df) {
    constexpr float DELTA_SCALE     = 8388608.0f;
    constexpr float INV_DELTA_SCALE = 1.0f / 8388608.0f;
    float scaled = df * DELTA_SCALE + (df >= 0.0f ? 0.5f : -0.5f);
    if (scaled > 524287.0f)  scaled = 524287.0f;
    if (scaled < -524288.0f) scaled = -524288.0f;
    int32_t s_bits = static_cast<int32_t>(scaled);
    return static_cast<float>(s_bits) * INV_DELTA_SCALE;
}

inline void jet_colormap_no_darkred(float v, unsigned char& r, unsigned char& g, unsigned char& b)
{
    v = std::fmin(std::fmax(v, 0.0f), 1.0f);

    float r_f = 0.0f, g_f = 0.0f, b_f = 0.0f;

    if (v < 0.125f) {
        r_f = 0.0f;
        g_f = 0.0f;
        b_f = 0.12f + 7.04f * v;
    }
    else if (v < 0.375f) {
        r_f = 0.0f;
        g_f = 4.0f * (v - 0.125f);
        b_f = 1.0f;
    }
    else if (v < 0.625f) {
        r_f = 4.0f * (v - 0.375f);
        g_f = 1.0f;
        b_f = 1.0f - 4.0f * (v - 0.375f);
    }
    else if (v < 0.875f) {
        r_f = 1.0f;
        g_f = 1.0f - 4.0f * (v - 0.625f);
        b_f = 0.0f;
    }
    else {
        r_f = 1.0f;
        g_f = 0.0f;
        b_f = 0.0f;
    }

    r = (unsigned char)(255.0f * r_f);
    g = (unsigned char)(255.0f * g_f);
    b = (unsigned char)(255.0f * b_f);
}

void lbm_step_cpu_aos(LBM &sim, float U0) {
    int Nx = sim.Nx;
    int Ny = sim.Ny;
    float omega = 1.0f / sim.tau;

    const float u2_in = U0 * U0;
    float inflow_df[Q];
    for (int q = 0; q < Q; ++q) {
        float cu_in = static_cast<float>(sim.cx[q]) * U0;
        inflow_df[q] = sim.w[q] * (3.0f * cu_in + 4.5f * cu_in * cu_in - 1.5f * u2_in);
    }

    const int bb[Q] = {0, 3, 4, 1, 2, 7, 8, 5, 6};

    for (int y = 0; y < Ny; ++y) {
        float prev_f_cell[Q] = {0.0f};

        for (int x = 0; x < Nx; ++x) {
            int id = idx(x, y, Nx);
            float f_cell[Q];

            // 1. Pull Streaming
            for (int q = 0; q < Q; ++q) {
                int src_x = x - sim.cx[q];
                if (src_x < 0) src_x = 0;
                if (src_x >= Nx) src_x = Nx - 1;

                int src_y = (y - sim.cy[q] + Ny) % Ny;
                f_cell[q] = sim.F[idx(src_x, src_y, Nx)].f[q];
            }

            if (x == 0) {
                for (int q = 0; q < Q; ++q) {
                    f_cell[q] = inflow_df[q];
                }
            } else if (x == Nx - 1) {
                for (int q = 0; q < Q; ++q) {
                    f_cell[q] = prev_f_cell[q];
                }
            }

            for (int q = 0; q < Q; ++q) {
                prev_f_cell[q] = f_cell[q];
            }

            float out_f[Q];
            float local_ux = 0.0f;
            float local_uy = 0.0f;

            if (sim.cylinder[id]) {
                for (int q = 0; q < Q; ++q) {
                    out_f[q] = f_cell[bb[q]];
                }
            } else {
                float delta_rho = 0.0f;
                for (int q = 0; q < Q; ++q) {
                    delta_rho += f_cell[q];
                    local_ux  += f_cell[q] * static_cast<float>(sim.cx[q]);
                    local_uy  += f_cell[q] * static_cast<float>(sim.cy[q]);
                }

                float local_rho = 1.0f + delta_rho;
                if (local_rho > 1e-6f) {
                    float inv_rho = 1.0f / local_rho;
                    local_ux *= inv_rho;
                    local_uy *= inv_rho;

                } else {
                    local_ux = 0.0f;
                    local_uy = 0.0f;
                }
                sim.rho[id] = local_rho;
                float u2 = local_ux * local_ux + local_uy * local_uy;
                for (int q = 0; q < Q; ++q) {
                float cu = static_cast<float>(sim.cx[q]) * local_ux + static_cast<float>(sim.cy[q]) * local_uy;
                float u_term = 3.0f * cu + 4.5f * cu * cu - 1.5f * u2;
                float dfeq   = sim.w[q] * (delta_rho + local_rho * u_term);
                out_f[q]     = f_cell[q] - omega * (f_cell[q] - dfeq);
                }
            }
            sim.ux[id] = local_ux;
            sim.uy[id] = local_uy;

            for (int q = 0; q < Q; ++q) {
                sim.Ftmp[id].f[q] = quantize_df_fpga(out_f[q]);
            }
        }
    }
    std::swap(sim.F, sim.Ftmp);
}

void compute_vorticity_and_render_cpu(LBM &sim, const std::vector<uint32_t>& lut_bgra) {
    int Nx = sim.Nx;
    int Ny = sim.Ny;

    std::fill(sim.vorticity, sim.vorticity + Nx * Ny, 0.0f);

    #pragma omp parallel for schedule(static)
    for (int y = 1; y < Ny - 1; ++y) {
        const int row_curr = y * Nx;
        const int row_prev = (y - 1) * Nx;
        const int row_next = (y + 1) * Nx;

        for (int x = 1; x < Nx - 1; ++x) {
            int id = row_curr + x;
            float dvydx = (sim.uy[id + 1] - sim.uy[id - 1]) * 0.5f;
            float duxdy = (sim.ux[row_next + x] - sim.ux[row_prev + x]) * 0.5f;

            sim.vorticity[id] = (dvydx - duxdy) * 5.0f;
        }
    }

    static const float inv_w_lut[17] = {
        0.0f,
        1.0f / 1.0f,  1.0f / 2.0f,  1.0f / 3.0f,  1.0f / 4.0f,
        1.0f / 5.0f,  1.0f / 6.0f,  1.0f / 7.0f,  1.0f / 8.0f,
        1.0f / 9.0f,  1.0f / 10.0f, 1.0f / 11.0f, 1.0f / 12.0f,
        1.0f / 13.0f, 1.0f / 14.0f, 1.0f / 15.0f, 1.0f / 16.0f
    };

    const int dy_arr[3] = {-1, 0, 1};
    const int dx_arr[3] = {-1, 0, 1};
    const float k_w[3][3]   = {{1.0f, 2.0f, 1.0f}, {2.0f, 4.0f, 2.0f}, {1.0f, 2.0f, 1.0f}};
    const int k_w_int[3][3] = {{1, 2, 1}, {2, 4, 2}, {1, 2, 1}};    

    const float noise_thresh = 0.00005f;
    const float wmax         = 0.035f;
    const float scale_w      = 1023.0f / (wmax - noise_thresh);
    const uint32_t bg_color  = lut_bgra[0];

    std::fill(sim.rgba_frame, sim.rgba_frame + Nx * Ny, bg_color);

    #pragma omp parallel for schedule(static)
    for (int y = 2; y < Ny - 2; y++) {
        const int row_curr = y * Nx;

        for (int x = 2; x < Nx - 2; x++) {
            int id = row_curr + x;
            if (sim.cylinder[id]) continue;

            int w_sum = 0;
            float val_sum = 0.0f;

            for (int ky = 0; ky < 3; ++ky) {
                int nid_row = (y + dy_arr[ky]) * Nx;

                for (int kx = 0; kx < 3; ++kx) {
                    int nid = nid_row + (x + dx_arr[kx]);

                    if (!sim.cylinder[nid]) {
                        val_sum += k_w[ky][kx] * sim.vorticity[nid];
                        w_sum   += k_w_int[ky][kx];
                    }
                }
            }

            float w_smooth = val_sum * inv_w_lut[w_sum];
            float w_clean  = std::fabs(w_smooth) - noise_thresh;

            if (w_clean > 0.0f) {
                int ci = (int)(w_clean * scale_w);
                if (ci > 1023) ci = 1023;
                sim.rgba_frame[id] = lut_bgra[ci];
            }
        }
    }
}

bool init_xrt_hardware(
    XRTContext                  &xrt_ctx,
    const std::string           &xclbin_path,
    const LBM                   &sim,
    const std::vector<uint32_t> &lut_bgra
) {
    try {
        xrt_ctx.device = xrt::device(0);
        auto xclbin_uuid = xrt_ctx.device.load_xclbin(xclbin_path);
        xrt_ctx.kernel_step = xrt::kernel(xrt_ctx.device, xclbin_uuid, "lbm_step_kernel_linebuffer");

        int cells = sim.Nx * sim.Ny;
        xrt_ctx.bo_F_init = xrt::bo(xrt_ctx.device, cells * sizeof(PackedSampleQ256), xrt_ctx.kernel_step.group_id(0));
        xrt_ctx.bo_rgba_out = xrt::bo(xrt_ctx.device, cells * sizeof(uint32_t), xrt_ctx.kernel_step.group_id(1));
        xrt_ctx.bo_cylinder = xrt::bo(xrt_ctx.device, cells * sizeof(unsigned char), xrt_ctx.kernel_step.group_id(2));
        xrt_ctx.bo_color_lut = xrt::bo(xrt_ctx.device, 1024 * sizeof(uint32_t), xrt_ctx.kernel_step.group_id(3));

        std::vector<PackedSampleQ256> packed_F(cells);
        for (int i = 0; i < cells; ++i) {
            packed_F[i] = pack_sample_q_256(sim.F[i]);
        }

        xrt_ctx.bo_F_init.write(packed_F.data());
        xrt_ctx.bo_F_init.sync(XCL_BO_SYNC_BO_TO_DEVICE);

        xrt_ctx.bo_cylinder.write(sim.cylinder);
        xrt_ctx.bo_cylinder.sync(XCL_BO_SYNC_BO_TO_DEVICE);

        xrt_ctx.bo_color_lut.write(lut_bgra.data());
        xrt_ctx.bo_color_lut.sync(XCL_BO_SYNC_BO_TO_DEVICE);

        xrt_ctx.bo_rgba_out.sync(XCL_BO_SYNC_BO_TO_DEVICE);

        xrt_ctx.initialized = true;
        return true;

    } catch (const std::exception& e) {
        std::cerr << "ERROR: XRT Initialization failed: " << e.what() << "\n";
        return false;
    }
}

struct Renderer {
    static constexpr int LUT_SIZE = 1024;

    int Nx;
    int Ny;
    int scale;
    std::string window_name;
    std::vector<uint32_t> lut_bgra;
    cv::Mat flipped_img;
    cv::Mat upscaled_img;

    Renderer(int Nx_, int Ny_, int scale_)
        : Nx(Nx_), 
          Ny(Ny_), 
          scale(scale_),
          window_name("LBM Karman Vortex (Cell180 FPGA Render)"),
          lut_bgra(LUT_SIZE),
          flipped_img(Ny_, Nx_, CV_8UC4, cv::Scalar(30, 0, 0, 255)),
          upscaled_img(Ny_ * scale_, Nx_ * scale_, CV_8UC4, cv::Scalar(30, 0, 0, 255)) {}

    bool init(ExecutionMode mode) {
        if (mode == ExecutionMode::CPU) {
            window_name += " [CPU AoS]";
        } else {
            window_name += " [KV260 FPGA XRT]";
        }
        cv::namedWindow(window_name, cv::WINDOW_NORMAL);
        cv::resizeWindow(window_name, Nx * scale, Ny * scale);

        for (int i = 0; i < LUT_SIZE; i++) {
            float t = (float)i / (float)(LUT_SIZE - 1);
            float t_boost = std::pow(t, 0.70);

            unsigned char r, g, b;
            // jet_colormap_no_darkred(t, r, g, b);
            jet_colormap_no_darkred(t_boost, r, g, b);

            // OpenCV CV_8UC4 (BGRA) 
            lut_bgra[i] = (0xFFu << 24) |
                          (static_cast<uint32_t>(r) << 16) |
                          (static_cast<uint32_t>(g) << 8) |
                          static_cast<uint32_t>(b);
        }

        return true;
    }

    void draw_rgba_fast(const uint32_t* __restrict rgba_frame) {
        cv::Mat src_wrap(Ny, Nx, CV_8UC4, const_cast<uint32_t*>(rgba_frame));
        cv::flip(src_wrap, flipped_img, 0);
        cv::resize(flipped_img, upscaled_img, upscaled_img.size(), 0, 0, cv::INTER_LINEAR);

        float cx_draw = (Nx / 6.0f) * scale;
        float cy_draw = (Ny - 1 - (Ny / 2.0f)) * scale;
        float r_draw = (Ny / 13.0f) * scale;
        cv::circle(
            upscaled_img, 
            cv::Point2f(cx_draw, cy_draw), 
            r_draw, 
            cv::Scalar(70, 70, 70, 255), 
            -1, 
            cv::LINE_AA
        );

        cv::imshow(window_name, upscaled_img);
    }

    bool handle_events() {
        int key = cv::waitKey(1);
        if (key > 0) {
            int ascii_key = key & 0xFF;
            if (ascii_key == 27 || ascii_key == 'q' || ascii_key == 'Q') {
                return false;
            }
        }    
        return true;
    }

    void shutdown() { 
        cv::destroyAllWindows(); 
    }
};

int main(int argc, char** argv) {
    ExecutionMode mode = ExecutionMode::CPU;
    std::string xclbin_path = "";

    if (argc > 1) {
        std::string arg1 = argv[1];
        if (arg1.find(".xclbin") != std::string::npos) {
            mode = ExecutionMode::FPGA;
            xclbin_path = arg1;
        }
    }

    LBM sim;
    sim.Nx = 512; 
    sim.Ny = 160; 
    sim.rho0 = 1.0f; 
    sim.tau = 0.520f; 
    sim.Nt = 500000000;

    std::cout << "=== Kria KV260 LBM Acceleration Project (Cell180 On-Chip + FPGA Color Render) ===\n";
    std::cout << "Grid Size: " << sim.Nx << " x " << sim.Ny << "\n";
    std::cout << "Execution Mode: " << (mode == ExecutionMode::CPU ? "CPU (AoS)" : "FPGA (XRT Pipeline)") << "\n";
    if (mode == ExecutionMode::FPGA) {
        std::cout << "Target XCLBIN: " << xclbin_path << "\n";
    }
    std::cout << "\n";

    lbm_init(sim);

    Renderer renderer(sim.Nx, sim.Ny, 4);
    renderer.init(mode);

    XRTContext xrt_ctx;
    uint32_t* mapped_rgba = sim.rgba_frame;

    if (mode == ExecutionMode::FPGA) {
        if (!init_xrt_hardware(xrt_ctx, xclbin_path, sim, renderer.lut_bgra)) {
            std::cerr << "FPGA initialization failed. Aborting.\n";
            lbm_free(sim);
            return -1;
        }
        mapped_rgba = xrt_ctx.bo_rgba_out.map<uint32_t*>();
    } else {
        lbm_convert_init_to_df_fpga(sim);
    }

    const int cells = sim.Nx * sim.Ny;
    std::vector<uint32_t> vis_rgba(cells, 0xFF1E0000);
    std::mutex vis_mutex;
    std::atomic<bool> has_new_frame{false};
    std::atomic<bool> stop_flag{false};

    std::thread compute_thread([&]() {
        int64_t start_time = cv::getTickCount();
        bool is_first_call = true;
        const float U0 = 0.065f;
        const int batch_steps = 20;

        std::vector<uint32_t> temp_rgba(cells, 0xFF1E0000);

        for (int it = 0; it < sim.Nt && !stop_flag.load(); it += batch_steps) {
            if (mode == ExecutionMode::CPU) {
                for (int s = 0; s < batch_steps; ++s) {
                    lbm_step_cpu_aos(sim, U0);
                }
            } else if (xrt_ctx.initialized) {
                int init_flag = is_first_call ? 1 : 0;
                is_first_call = false;

                auto run = xrt_ctx.kernel_step(
                    xrt_ctx.bo_F_init,
                    xrt_ctx.bo_rgba_out,
                    xrt_ctx.bo_cylinder,
                    xrt_ctx.bo_color_lut,
                    sim.Nx, sim.Ny, sim.tau, U0, sim.rho0,
                    batch_steps,
                    init_flag
                );
                run.wait();
            }

            if (!has_new_frame.load()) {
                if (mode == ExecutionMode::FPGA && xrt_ctx.initialized) {
                    xrt_ctx.bo_rgba_out.sync(XCL_BO_SYNC_BO_FROM_DEVICE);
                    std::memcpy(temp_rgba.data(), mapped_rgba, cells * sizeof(uint32_t));
                } else if (mode == ExecutionMode::CPU) {
                    compute_vorticity_and_render_cpu(sim, renderer.lut_bgra);
                    std::memcpy(temp_rgba.data(), sim.rgba_frame, cells * sizeof(uint32_t));
                }

                {
                    std::lock_guard<std::mutex> lock(vis_mutex);
                    std::swap(vis_rgba, temp_rgba);
                }
                has_new_frame.store(true);
            }

            if (it % 1000 == 0 && it > 0) {
                double current_time = (cv::getTickCount() - start_time) / cv::getTickFrequency();
                double fps = it / current_time;
                std::cout << "Step " << it << "/" << sim.Nt
                          << " | Elapsed Time: " << std::fixed << std::setprecision(2) << current_time << "s"
                          << " | Avg Speed: " << fps << " steps/sec\n";
            }
        }

        stop_flag.store(true);
    });

    std::vector<uint32_t> draw_rgba(cells, 0xFF1E0000);

    while (!stop_flag.load()) {
        if (!renderer.handle_events()) {
            stop_flag.store(true);
            break;
        }

        if (has_new_frame.load()) {
            {
                std::lock_guard<std::mutex> lock(vis_mutex);
                std::swap(draw_rgba, vis_rgba);
                has_new_frame.store(false);
            }
            renderer.draw_rgba_fast(draw_rgba.data());
        }

        std::this_thread::sleep_for(std::chrono::milliseconds(16)); // 60fps
    }
    
    compute_thread.join();

    mapped_rgba = nullptr;
    if (xrt_ctx.initialized) {
        xrt_ctx.bo_color_lut = xrt::bo();
        xrt_ctx.bo_cylinder  = xrt::bo();
        xrt_ctx.bo_rgba_out  = xrt::bo();
        xrt_ctx.bo_F_init    = xrt::bo();
        xrt_ctx.kernel_step  = xrt::kernel();
        xrt_ctx.device       = xrt::device();
        xrt_ctx.initialized  = false;
    }

    renderer.shutdown();
    lbm_free(sim);

    std::cout << "Simulation completed.\n";
    return 0;
}
