# IMU initialization (Zuniga-Noel et al., RA-L 2021) -- analytical vs. iterative IMU init on EuRoC.
#
# Build:   docker build --progress=plain -t osrr/dzunigan__imu_initialization:demo .
#
# Run the default demo (CPU only, headless, ~4-5 min): runs experiment02 (ORB-SLAM keyframes, 20 KFs,
# paper Table II), experiment01 (ground-truth poses, k = 5/10/20/50/75, Table I) and experiment01c
# (solving time vs. number of KFs, Fig. 1) on the 11 bundled EuRoC sequences, for all five methods (Iterative w/o prior, Iterative [ORB-SLAM3 inertial-only], MQH, Ours w/o prior, Ours),
# prints the paper-style tables and compares them with the authors' reference results in
# data/experiments.zip. Ends with "[demo] RESULT: PASS|FAIL".
#          docker run --rm --name osrr_imuinit osrr/dzunigan__imu_initialization:demo
#
# Options (env):  EXPERIMENTS="exp02 exp01 exp01c"   (default; pick a subset, e.g. EXPERIMENTS=exp02 ~20 s)
#                 SEQUENCES="V1_01_easy MH_01_easy"   (subset)
#          docker run --rm -u $(id -u):$(id -g) -v $PWD/out:/out osrr/dzunigan__imu_initialization:demo
# Results (/out/<exp>/*.csv, /out/logs, /out/summary.txt) are written to /out inside the container.
#
# Individual binaries: /imu_init/build/{experiment01,experiment01c,experiment02} <dataset_dir>

FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
# Ubuntu 22.04 ships Ceres 2.0.0, the exact version the README was tested with.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake libboost-filesystem-dev libboost-system-dev \
        libeigen3-dev libgflags-dev libgoogle-glog-dev libceres-dev \
        python3 python3-numpy unzip \
    && rm -rf /var/lib/apt/lists/*

COPY . /imu_init
WORKDIR /imu_init
ARG JOBS=3
RUN mkdir -p build && cd build && cmake .. -DCMAKE_BUILD_TYPE=Release && make -j${JOBS} \
    && mkdir -p /imu_init/reference && cd /imu_init/reference && unzip -q ../data/experiments.zip

CMD ["bash", "/imu_init/docker/run_demo.sh"]
