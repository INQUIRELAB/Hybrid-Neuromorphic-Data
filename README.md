# Hybrid Neuromorphic Circuits - Frozen Review Dataset (v1.0.0)

Dataset and verification code for *"Hybrid Neuromorphic Circuits: A Device-Circuit-Architecture Review of Emerging Hardware for CMOS Integration"* 



## Coding Protocol
- **Tiers:** `T1` integrated chip with on-chip CMOS periphery; `T2` fabricated array/macro or externally instrumented setup; `T3` single/uncoupled device; `T4` simulation/model; `T5` review.
- **Edge cases (E1-E6):** E1/E6 split fabricated device (`T3`, `Ac=0`) from calibrated simulation (`T4`, `Ac=1`); E2 externally controlled array -> `T2`; E3 FPGA host I/O keeps `T1` (off-chip layers tested under P1/P3), bare array on FPGA -> `T2`; E4 pure-CMOS comparator excluded from in-scope base; E5 integrated photoelectronic chip -> `T1`, passive SOI/bench -> `T2`.
- **Presence flags (`Nd, Ac, Bl, Ev, Eb, La, En, Rt`):** `0` if empty or starting with `NR` / `not reported`, else `1`; `Eb=0` whenever `Ev=0`.
- **Screen (`P1 -> P2 -> P3`):** `PASS` pairs measured hardware task accuracy with measured absolute energy/power covering the evaluated computation. `P1` simulated/qualitative/primitive accuracy or software core layers; `P2` no measured absolute task energy/power (rates, projections, simulations, device-only); `P3` measured energy excludes off-chip host/FPGA computation.

## Search Protocol
OpenAlex title/abstract query (16 July 2026; English journal articles, 1 Jan 2012-16 Jul 2026; 13,812 raw -> 1,432 in 34 journals -> 1,420 minus 7 editorials/5 errata -> 1,416 minus 4 DOI duplicates):

`(memristor OR memristive OR RRAM OR ReRAM OR "phase change memory" OR PCM OR FeFET OR "ferroelectric tunnel junction" OR spintronic OR "magnetic tunnel junction" OR "spin-orbit torque" OR photonic OR nanophotonic OR memtransistor OR "in-sensor computing" OR retinomorphic OR "2D material" OR ECRAM OR "organic electrochemical transistor" OR "reservoir computing") AND (neuromorphic OR "spiking neural network" OR "in-memory computing" OR "compute-in-memory" OR "computing-in-memory" OR "artificial synapse" OR "photonic neural network" OR "optical neural network" OR "reservoir computing" OR "analog computing" OR "matrix multiplication" OR "matrix-vector" OR "vector-matrix" OR "neural network accelerator" OR synaptic OR "artificial neuron") AND (CMOS OR chip OR macro OR crossbar OR wafer OR silicon OR ASIC OR die OR tapeout OR "tape-out" OR monolithic OR "integrated circuit" OR accelerator OR processor OR "on-chip" OR SoC)`

**34 target journals:** Nature Communications, IEEE Transactions on Electron Devices, Scientific Reports, IEEE Transactions on Circuits and Systems I Regular Papers, IEEE Transactions on Computer-Aided Design of Integrated Circuits and Systems, IEEE Electron Device Letters, IEEE Access, Nature Electronics, Science Advances, Frontiers in Neuroscience, IEEE Transactions on Very Large Scale Integration (VLSI) Systems, IEEE Transactions on Neural Networks and Learning Systems, IEEE Journal on Exploratory Solid-State Computational Devices and Circuits, Optica, IEEE Transactions on Nanotechnology, Light Science & Applications, Nature, IEEE Transactions on Biomedical Circuits and Systems, Communications Physics, Nature Photonics, npj Unconventional Computing, IEEE Journal of Solid-State Circuits, Communications Engineering, Nature Nanotechnology, npj 2D Materials and Applications, Nature Materials, Communications Materials, Science, IEEE Micro, IEEE Solid-State Circuits Letters, Nature Reviews Electrical Engineering, Nature Machine Intelligence, Nature Reviews Physics, Proceedings of the IEEE.
