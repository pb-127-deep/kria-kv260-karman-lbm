echo "=== Unloading previous app ==="
sudo xmutil unloadapp

sleep 1

sudo grep "" /sys/class/uio/uio*/maps/map0/addr


echo "=== Loading karman Votex app ==="
sudo xmutil loadapp karman
if [ $? -ne 0 ]; then
    echo "Error: Failed to loadapp karman"
    exit 1
fi

sleep 1

sudo xbutil examine

sleep 1

echo "=== Running karmanSup executable ==="
sudo DISPLAY=${DISPLAY:-:1} XAUTHORITY=/run/user/1000/gdm/Xauthority ./karman /usr/lib/firmware/xilinx/karman/karman.xclbin
