CXX      := g++
CXXFLAGS := -O3 -std=c++17 -fopenmp -pthread -Wall

# Support both Ubuntu apt (/usr/include/xrt) and manual Xilinx XRT (/opt/xilinx/xrt) paths
INCLUDES := -I/usr/include/xrt \
            -I/opt/xilinx/xrt/include \
            -I/opt/xilinx/xrt/include/xrt

LDFLAGS  := -L/opt/xilinx/xrt/lib
LDLIBS   := -lxrt_coreutil $(shell pkg-config --cflags --libs opencv4)

TARGET   := karman
SRC      := host/main.cpp
FW_DIR   := /usr/lib/firmware/xilinx/karman

.PHONY: all clean install-fw

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(SRC) -o $(TARGET) $(LDFLAGS) $(LDLIBS)

install-fw:
	sudo mkdir -p $(FW_DIR)
	sudo cp hardware/karman.xclbin hardware/karman.bit.bin hardware/karman.dtbo hardware/shell.json $(FW_DIR)/

clean:
	rm -f $(TARGET)
