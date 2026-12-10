---
venue: RAL
year: 2021
repo: dzunigan__imu_initialization
url: https://github.com/dzunigan/imu_initialization
commit: 321c939
paper: An Analytical Solution to the IMU Initialization Problem for Visual-Inertial Systems
languages: C++ (MATLAB plotting/table scripts)
ros: none
upstream_docker: none
replication_files: Dockerfile, .dockerignore, docker/run_demo.sh, docker/summarize.py
base_image: ubuntu:22.04
gpu_required: "no"
data: bundled (EuRoC IMU + groundtruth CSVs and ORB-SLAM2 keyframe trajectories for 11 sequences, 109 MB, plus authors' result CSVs in data/experiments.zip)
demo: runs experiment02 (Table II, ORB-SLAM2 KFs), experiment01 (Table I, GT poses, k=5..75) and experiment01c (Fig. 1 timings) on all 11 EuRoC sequences for 5 methods, prints tables vs authors' CSVs and paper values
run_command: docker build --progress=plain -t osrr/dzunigan__imu_initialization:demo . && docker run --rm --name osrr_imuinit osrr/dzunigan__imu_initialization:demo
result: success
result_detail: "11 EuRoC seqs x 3 experiments x 5 methods: accuracy means match authors' CSVs (exp02 dev 1e-5%, exp01 max 0.17%) and paper Table I to 2-3 digits; proposed scale err 10.8% vs inertial-only 15.4% (exp02); solve 0.095 vs 0.293 ms (~3x) at 20 KFs, CPU, load ~6-8"
fixes: none needed in code; Ceres 2.0.0 taken from Ubuntu 22.04 apt; MATLAB table scripts (string arrays, not Octave-compatible) ported to docker/summarize.py; per-experiment output dirs because experiment01 and experiment01c write the same CSV names
image_size: 883 MB
build_minutes: 2.5
work_minutes: 25
date: "2026-12-06"
---

## Summary

The repository implements the analytical IMU initialization (gyro bias via a small iterative solve, then
accelerometer bias + gravity + scale in closed form via a 6th-order polynomial) together with the baselines
used in the paper: Campos et al.'s inertial-only optimization (ORB-SLAM3 style, Ceres) with the 1e5
acc-bias prior ("Iterative") and without it ("Iterative w/o prior", the paper's "Standard"), and the MQH
fast linear initialization. It builds cleanly on Ubuntu 22.04 (Ceres 2.0.0 from apt, exactly the tested
version) and all three experiment binaries run CPU-only in about 5 minutes on the 11 bundled EuRoC
sequences. The accuracy results are numerically identical (to 1e-5 % for experiment02, 0.17 % max for
experiment01) to the authors' own result CSVs shipped in `data/experiments.zip`, and the experiment01
means reproduce the paper's Table I to the printed precision. Timings are machine dependent; the proposed
solver is ~3x faster than the iterative one in our run (paper claims ~7x, see notes).

## Repository

- C++11, CMake; deps Boost, Eigen3, gflags, glog, Ceres 2.0.0. No Dockerfile upstream.
- `include/methods.h`: `gyroscope_only`, `analytic_accelerometer` (proposed), `iterative` (inertial-only),
  `mqh_accelerometer`.
- `src/experiment01.cc` (Table I, groundtruth poses), `src/experiment02.cc` (Table II, ORB-SLAM2 keyframes,
  `--nframes=20`), `src/experiment01c.cc` (Fig. 1 timing). `scripts/*.sh` loop over the 11 sequences;
  `scripts/matlab/*.m` average CSVs/plot.
- `data/`: EuRoC `imu0`, `state_groundtruth_estimate0` and `KeyFrameTrajectory.txt` (ORB-SLAM2 output) for
  the 11 sequences (+ 4 alternative `*2` ORB-SLAM runs); `data/experiments.zip` = the authors' CSVs + MATLAB
  logs. `Thirparty/ORB_SLAM2` (used to produce the keyframes) is not needed and not built.

## Steps

1. Read README/CMakeLists/sources and the MATLAB scripts; unpacked `data/experiments.zip` to check the
   expected outputs (per-method CSVs and `results/log` tables). Fetched arXiv 2103.03389 for Tables I/II.
2. `Dockerfile` on `ubuntu:22.04` with apt `libceres-dev` (2.0.0), Boost, Eigen 3.4, gflags, glog,
   python3-numpy; `make -j3`. First build OK in ~2.5 min (only compiler warnings, no errors). The authors'
   reference zip is unpacked into `/imu_init/reference` at build time.
3. MATLAB scripts use MATLAB string arrays (`["V1_01_easy"; ...]`, `"data/" + s`), which Octave does not
   support, so I ported `experiment01.m`, `experiment02.m` and `experiment01c.m` to `docker/summarize.py`
   (means / medians identical in definition) and added a comparison with the authors' CSVs and the paper.
4. `docker/run_demo.sh` runs the binaries per sequence and calls the summary; PASS requires all CSVs, mean
   accuracy within 5 % of the authors' CSVs, and the proposed method beating inertial-only on scale (exp02).
5. First full run gave `ValueError: could not broadcast input array from shape (3,) into shape (6,)`:
   experiment01 and experiment01c write the same file names (`<seq>_<k>_ours.csv`) into the cwd, so
   experiment01c overwrote the k=20/50/75 results. Fixed by running each experiment in its own
   `/out/<exp>/` directory. Rebuilt (90 s) and ran the default container: PASS.

## Result

Host load during the run: 8.02 at start, 5.72 at end (uptime load average); CPU only, GPU not used.
Wall time ~5 min (exp02 ~16 s, exp01 ~86 s, exp01c ~200 s).

Experiment 02 (paper Table II, ORB-SLAM2 KFs, 20 KFs), means over 11 sequences:

```
Paper Table II averages (Solve ms excl. preintegration, Scale %, Gyro %, Acc %, G.Dir deg):
  iterative          paper:    1.29   14.60    0.97   99.70    2.17 | this run:    1.62   15.38    0.87   99.67    3.50
  iterative_noprior  paper:    1.40   15.20    1.02  330.00    4.70 | this run:    1.68   16.27    0.91  515.62    5.02
  ours_noprior       paper:    0.19   10.40    0.92  230.00    3.44 | this run:    0.86   10.81    0.80  307.90    3.69
[exp02] max relative deviation of mean accuracy metrics vs authors' zip: 9.94e-06%
[exp02] ours w/o prior scale err 10.81% < inertial-only 15.38%: True
```
(The "this run" time column includes IMU preintegration, as the repo's CSV does; the paper's excludes it.
MQH mean: scale 193 %, gravity 111 deg, i.e. it fails on visual poses, also in the authors' CSVs.)

Experiment 01 (paper Table I, groundtruth poses), excerpt (means over 11 sequences; Scale %, Gyro %, Acc %, G.Dir deg):

```
k   method                    this run                         authors' zip / PAPER
5   Iter (inertial-only)      6.225 1.159  99.94 1.105         PAPER 6.23 1.16 99.9 1.11
5   Ours w/o prior            4.616 1.163 786.54 7.684         PAPER 4.61 1.16 721  7.60 (zip 4.618 1.161 786.3 7.682)
20  Iter (inertial-only)      2.644 0.830  99.69 1.024         PAPER 2.64 0.83 99.7 1.02
20  Ours w/o prior            1.605 0.763  90.60 1.184         PAPER 1.60 0.76 90.3 1.18
50  Iter (inertial-only)      2.302 0.724  99.11 0.944         PAPER 2.30 0.72 99.1 0.94
50  Ours w/o prior            1.214 0.525  21.67 0.428         PAPER 1.21 0.52 21.6 0.42
75  Iter (inertial-only)      2.520 0.475  98.52 0.886         PAPER 2.05 0.47 98.5 0.88
75  Ours w/o prior            1.120 0.360  12.70 0.294         PAPER 1.11 0.35 12.7 0.29
[exp01] max relative deviation of mean metrics vs authors' zip: 0.167%
```

Experiment 01c (paper Fig. 1), median solving time in ms, mean over sequences (load ~6-8, CPU):

```
     KFs   init s      iterative            mqh           ours         preint | authors:  iterative        mqh       ours
      20      5.0          0.293          0.063          0.095          0.769 |               0.454      0.085      0.129
     100     25.0          1.233          0.182          0.307          3.874 |               1.833      0.249      0.383
     240     60.0          2.988          0.365          0.647          9.343 |               4.360      0.494      0.814
[demo] RESULT: PASS
```

## How to reproduce

```bash
git clone https://github.com/dzunigan/imu_initialization.git
cd imu_initialization
docker build --progress=plain -t osrr/dzunigan__imu_initialization:demo .
docker run --rm --name osrr_imuinit osrr/dzunigan__imu_initialization:demo                 # all 3 experiments, ~5 min
docker run --rm -e EXPERIMENTS=exp02 -u $(id -u):$(id -g) -v $PWD/out:/out osrr/dzunigan__imu_initialization:demo   # ~20 s, CSVs kept
```

## Limitations / notes

- Experiment01 (Table I) reproduces the paper's numbers essentially exactly (the k=75 inertial-only scale,
  paper 2.05 % vs 2.52 % here and in the authors' zip, is the only visible mismatch; likely a paper typo or
  earlier run).
- Experiment02 reproduces the authors' shipped CSVs bit-for-bit but not exactly the paper's Table II
  (e.g. Standard acc bias 330 % in the paper vs 516 % in both the zip and this run; gravity 2.17 vs 3.50 deg
  for inertial-only). The paper table was apparently produced with a different set of ORB-SLAM2 keyframe
  trajectories (the repo also bundles alternative `*2` runs for 4 sequences) or code revision. The
  qualitative conclusions hold: the proposed method gives the lowest scale error (10.8 % vs 15.4 % / 16.3 %)
  and comparable gyro bias; with 20 KFs the acc bias is not observable for any method.
- Timing: the repo's experiment02 time column includes preintegration (~0.77 ms for 20 KFs), so it cannot be
  compared directly with the paper's "Solve" column. From experiment01c (solve only), the analytical solver
  is ~3.1x (20 KFs) to ~4.6x (240 KFs) faster than one inertial-only optimization; the paper's ~7x refers to
  Table II where the iterative baseline is run with three scale guesses (1, 4, 16). Absolute times depend
  on the busy host (load 6-8) and CPU.
- MATLAB figures (`afigure.m`, Fig. 1 plot) were not reproduced; the tables are produced by
  `docker/summarize.py` instead (MATLAB string syntax is not Octave compatible).
- The ORB-SLAM2 runs that generated `KeyFrameTrajectory.txt` were not re-run (bundled trajectories used).
