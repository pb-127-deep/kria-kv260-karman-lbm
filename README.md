# Kria KV260 Real-Time Karman Vortex Simulation (D2Q9 LBM)

**Language:** English | [日本語](./README_ja.md)

This project implements a real-time fluid simulation and visualization of a Kármán vortex street using the 2D 9-velocity (D2Q9) Lattice Boltzmann Method (LBM) on the AMD Kria KV260 Vision AI Starter Kit.

# Demo

![Karman Vortex Demo](images/karman_speed_comparison_512x320.png)

https://github.com/user-attachments/assets/0b028c87-dfcb-457d-a1f7-8bb94b021a03

### What Makes This Project Unique
While the Kria KV260 is commonly used for edge AI and computer vision applications, this project explores a different use case by implementing a self-contained, FPGA-based fluid simulation system.

The design utilizes the KV260's on-chip UltraRAM resources together with FPGA parallel processing to retain the simulation working set on-chip, greatly reducing dependence on external DDR memory during simulation steps.

For a simulation grid of 512 × 160 cells, the hardware achieves over 500 simulation steps per second at a stable 125 MHz clock frequency through a combination of parallel pipelining and compact data organization.

The design has also demonstrated reliable continuous operation for more than 24 hours on physical hardware. Measured board-level power consumption increases by approximately 2 W between idle and active simulation operation.

Rather than targeting maximum computational throughput, the project focuses on demonstrating how moderate FPGA resources can be used to achieve real-time fluid simulation with predictable performance, low memory bandwidth requirements, and modest power consumption.

## Repository Structure

```text
.
├── hls/
│   ├── Karman_hls.cpp                           # Vitis HLS kernel source code
│   ├── run_hls.tcl                              # Tcl script for Vitis HLS synthesis & export.xo generation
│   └── design_utils.cfg                         # AXI port assignment & Vivado optimization settings for v++ linking
├── host/
│   └── main.cpp                                 # Host-side C++ application (XRT + OpenCV)
├── images/
│   └── karman_speed_comparison_512x320.png      # Speed comparison screenshot
├── hardware/
│   ├── karman.xclbin                            # Pre-built XRT kernel binary
│   ├── karman.bit.bin                           # Pre-built FPGA bitstream
│   ├── karman.dtbo                              # Pre-built Device Tree Overlay
│   └── shell.json                               # Configuration file for xmutil loading
├── scripts/
│   ├── build_xclbin.sh                          # Example v++ linking command script
│   └── run_karman.sh                            # Firmware loading & execution script on KV260 hardware
├── videos/
│   └── karman_fpga_vs_cpu_512x320.mp4           # Demo video (FPGA vs CPU)
├── Makefile                                     # Makefile for building the host application
├── LICENSE                                      # License file (MIT License)
├── README.md                                    # English README (this file)
└── README_ja.md                                 # Japanese README
```

## Architecture Overview

* **On-Chip Self-Contained Data Storage (Cell180 / Cell360 Packing)**
  * Extracts only the non-equilibrium components from the 9 directional distribution functions of the D2Q9 model and quantizes them into 20-bit fixed-point values per direction (20 bits × 9 directions = 180 bits per cell).
  * Packs two cells (360 bits) into a single word to store all 81,920 cells inside the KV260's on-chip UltraRAM (using 50 blocks), eliminating per-step DDR read/write bottlenecks.
* **Streaming Propagation via 3-Line Buffer**
  * Gathers data from neighboring cells using a 3-row circular buffer implemented in on-chip BRAM, shifting data sequentially to prevent read-after-write hazards during in-place memory updates.
* **In-Hardware Vorticity Calculation & Color Mapping**
  * Every 20 simulation steps, the FPGA computes vorticity from the velocity field, applies a 3×3 smoothing filter, and converts the result to RGBA via a lookup table (LUT). Only the rendered frame (~328 KB) is written back to DDR, drastically reducing CPU load and bus traffic.
* **Distributed AXI HP/HPC Port Assignment (`design_utils.cfg`)**
  * Separates memory interfaces across distinct ports—initial data (`HP1`), rendered output (`HP3`), and cylinder mask / color LUT (`HPC1`)—to avoid routing congestion and improve timing closure and bus efficiency.
* **CPU Reference Comparison Mode**
  * Simply changing command-line arguments switches between the FPGA hardware kernel and a multi-threaded CPU implementation (OpenMP) using identical quantization precision and boundary conditions for direct visual and speed comparison.
* **Scaling Resolution Beyond 512 × 160 (Design Trade-offs)**
  * While 14 of the KV260's 64 UltraRAM blocks remain unused, scaling the grid resolution up to 512 × 192 (using 60 blocks) is theoretically possible without sacrificing 20-bit precision. However, pushing UltraRAM utilization above 90% would likely cause severe routing congestion and timing closure challenges, making 512 × 160 (50 blocks) the practical sweet spot.  

## Getting Started

You can reproduce the simulation directly on the Kria KV260 hardware without installing the Vitis development suite by using the included pre-built hardware binaries (`karman.xclbin`, `karman.bit.bin`, `karman.dtbo`).

### Prerequisites

* **Hardware**
  * AMD Kria KV260 Vision AI Starter Kit
  * HDMI-compatible display and HDMI cable
  * USB keyboard and mouse (or an SSH connection)
* **Software (on KV260)**
  * Official Ubuntu 22.04 LTS image (e.g., `iot-limerick-kria-classic-desktop-2204-20240304-165.img.xz`)
  * XRT (Xilinx Runtime) and `xmutil` packages
  * OpenCV 4, `g++` with OpenMP support, and required development libraries

*(Note: Rebuilding the hardware from source requires Vitis / Vivado 2022.2 and the KV260 base platform installed on a host PC.)*

### Installing & Running on Kria KV260

#### Step 1: Initial KV260 Setup & XRT Environment Configuration

On a fresh boot using the official SD card image (`iot-limerick-kria-classic-desktop-2204-20240304-165.img.xz`), you must update the system kernel and install the XRT runtime in the following specific order:

1. **System Update & Pre-Reboot**
   Update the system first and reboot so that any kernel updates are active before building the XRT DKMS kernel drivers.
   ```bash
   sudo apt update && sudo apt upgrade -y
   sudo reboot
   ```

2. **Install Development Tools, Libraries & XRT Runtime**
   After rebooting, install the required build dependencies along with `xrt` and `xmutil`, then reboot once more to apply all system configurations.
   ```bash
   sudo apt update
   sudo apt install -y \
     git \
     build-essential \
     pkg-config \
     libopencv-dev \
     uuid-dev \
     ocl-icd-opencl-dev \
     xrt \
     xmutil
   sudo reboot
   ```

#### Step 2: Building & Running the Application

After the final reboot, clone the repository, install the firmware, and launch the simulation:

1. **Clone the Repository**
   ```bash
   git clone https://github.com/pb-127-deep/kria-kv260-karman-lbm.git
   cd kria-kv260-karman-lbm
   ```

2. **Deploy Firmware Files**
   Copy the pre-built hardware binaries to `/usr/lib/firmware/xilinx/karman/` (alternatively, you can run `make install-fw`).
   ```bash
   sudo mkdir -p /usr/lib/firmware/xilinx/karman
   sudo cp hardware/karman.xclbin hardware/karman.bit.bin hardware/karman.dtbo hardware/shell.json /usr/lib/firmware/xilinx/karman/
   ```

3. **Build the Host Application**
   Compile `main.cpp` using the provided `Makefile` to generate the `karman` executable.
   ```bash
   make
   ```
   *(If you prefer to compile manually without `make`, run the following command:)*
   ```bash
   g++ -O3 -std=c++17 -fopenmp -pthread host/main.cpp -o karman \
       -I/usr/include/xrt -I/opt/xilinx/xrt/include -I/opt/xilinx/xrt/include/xrt \
       -L/opt/xilinx/xrt/lib -lxrt_coreutil \
       $(pkg-config --cflags --libs opencv4)
   ```

4. **Run (Load Firmware & Start Real-Time HDMI Rendering)**
   Running `run_karman.sh` unloads any active overlays, loads the `karman` bitstream via `xmutil loadapp karman`, verifies device recognition with `xbutil examine`, and starts the simulation. Press `q` or `ESC` in the display window to exit.
   ```bash
   chmod +x scripts/run_karman.sh
   sudo ./scripts/run_karman.sh
   ```

## Running the Tests

Running `./karman` without arguments launches the CPU-only reference mode on the KV260's ARM Cortex-A53 cores. This allows you to verify that it produces the exact same Kármán vortex street pattern as the FPGA version while comparing execution speeds (steps/sec).

```bash
# Run in CPU-only mode for comparison
DISPLAY=${DISPLAY:-:1} ./karman
```

## Rebuilding Hardware from Source (Optional)

Follow these steps to regenerate the hardware binaries after modifying the Vitis HLS source code (`Karman_hls.cpp`):

1. **RTL Synthesis with Vitis HLS (Generate `export.xo`)**
   In the Vitis IDE terminal, navigate to the `hls/` directory containing `Karman_hls.cpp` and run the Tcl script (target clock: 125 MHz / target device: `xck26-sfvc784-2LV-c`).
   ```bash
   vitis_hls -f run_hls.tcl
   ```

2. **Link with `v++` to Generate `karman.xclbin`**
   Update the platform path to match your local environment, then run `v++` linking with `design_utils.cfg`.
   ```bash
   v++ -l -t hw \
     --platform /home/<user>/platforms/xilinx_kv260_ispMipiRx_vcu_DP_202220_1/kv260_ispMipiRx_vcu_DP.xpfm \
     --clock.defaultFreqHz 125000000 \
     --save-temps \
     --advanced.param compiler.addOutputTypes=hw_export \
     -o karman.xclbin export.xo \
     --config design_utils.cfg
   ```

   ```bash
   echo "Extracting bit.bin from xclbin..."
   xclbinutil --dump-section BITSTREAM:RAW:karman.bit.bin --input karman.xclbin
   echo "Done!"
   ```

   **Important: `design_utils.cfg` Configuration**
   Ensure `design_utils.cfg` contains the following settings to distribute AXI port bandwidth (`HP1` / `HP3` / `HPC1`) and apply the Vivado implementation strategy for improved post-route timing closure:
   ```ini
   [connectivity]
   sp=lbm_step_kernel_linebuffer_1.F_init:HP1
   sp=lbm_step_kernel_linebuffer_1.rgba_out:HP3
   sp=lbm_step_kernel_linebuffer_1.cylinder:HPC1
   sp=lbm_step_kernel_linebuffer_1.color_lut_in:HPC1

   [vivado]
   prop=run.impl_1.STRATEGY=Performance_ExplorePostRoutePhysOpt
   ```

3. **Generate `.dtbo`**

   Use Vitis / XSCT and the Device Tree Compiler (dtc) on the generated hardware export (.xsa) to create karman.dtbo, then transfer it along with shell.json to your KV260.


## Deployment

* **Notes on Extended Continuous Operation**
  * By default, the program is configured to run for 500,000,000 steps (approximately 200 hours at 500 steps/sec).
  * For long-duration tests, ensure the KV260 cooling fan is functioning properly and use a terminal multiplexer such as tmux or screen when running over SSH.

## Built With

* [Vitis HLS / Vitis 2022.2](https://www.amd.com/en/support/downloads/adaptive-socs-and-fpgas/development-tools/2022-2.html) - High-Level Synthesis and hardware linking
* [XRT (Xilinx Runtime)](https://github.com/xilinx/xrt) - Host-FPGA control and memory management
* [OpenCV](https://opencv.org) - Frame upscaling and real-time HDMI display output

## Contributing

Feedback, bug reports, documentation improvements, and experimental results with different grid sizes or boundary conditions are warmly welcomed via Issues or Pull Requests. Your contributions help improve the reproducibility and quality of this repository.
Please note that the author is not a professional FPGA or software engineer, and therefore cannot provide individual technical support, troubleshooting, or assistance with environment setup and build errors. Thank you for your understanding.

## License

* **Source Code & Scripts (Vitis HLS, C++, Tcl, Shell, Makefile):** Released under the MIT License.
* **Pre-built Binaries (.xclbin, .bit.bin, .dtbo):** Generated using AMD Vitis/Vivado. These files contain AMD/Xilinx proprietary IP and are provided solely for execution on targeted AMD/Xilinx hardware platforms in accordance with AMD's terms and conditions.

## Acknowledgments

* **ACRi Room:** For providing an invaluable environment to work with real FPGA hardware during the early stages of my FPGA learning journey (since September 2024).
* **"FPGA Programming Taizen: Xilinx Edition, 2nd Ed." (by Masaru Kobayashi):** A foundational guide that supported my learning from the ground up.
* **Open-Source & Freeware Communities:** Grateful to GitHub and all communities that freely share development tools and technical knowledge.
* **My Family:** Heartfelt thanks to my family—especially my wife—for warmly supporting my daily trial and error.


