# 1. Make the project name "karman"
open_project karman

# 2. Top function name
set_top lbm_step_kernel_linebuffer

# 3. C++ source file name
add_files Karman_hls.cpp

# 4. pen_solution "solution1" and specify the target device (Kria KV260)
open_solution "solution1" -flow_target vitis
set_part {xck26-sfvc784-2LV-c}

# 5. Set target clock (8ns = 125MHz)
create_clock -period 8 -name default

# 6. Important Configuration to avoide Routing Congestion and Timing Errors
config_rtl -reset control
config_compile -pipeline_style stp

# 7. Execute C Synthesis
csynth_design

# 8. Export RTL (.xo file) for v++ link
export_design -format xo -output export.xo

# 9. Closing comand "vitis_hls -f run_hls.tcl"
exit
