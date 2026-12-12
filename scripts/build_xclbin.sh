#!/bin/bash

v++ -l -t hw \
  --platform /home/username/platforms/xilinx_kv260_ispMipiRx_vcu_DP_202220_1/kv260_ispMipiRx_vcu_DP.xpfm \
  --clock.defaultFreqHz 125000000 \
  --save-temps \
  --advanced.param compiler.addOutputTypes=hw_export \
  -o karman.xclbin export.xo \
  --config design_utils.cfg


echo "Extracting bit.bin from xclbin..."
xclbinutil --dump-section BITSTREAM:RAW:karman.bit.bin --input karman.xclbin
echo "Done!"
