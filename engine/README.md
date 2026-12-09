# engine/ — GPU compute and real-time viewer (Vulkan 1.3)

Two parts, reusing the Sgr A* engine pattern (`vk/` context, descriptors, pipelines; GLSL compute shaders):

- **`yf23_gpu`: headless compute.** It needs no window, so large sweeps can run on a workstation or a cloud GPU.
  - Shooting-and-bouncing-ray radar scattering (Gate 17).
  - The 3D Euler solver (Gate 6).
  - Optionally Method of Moments matrix fill and solve (Gate 16).
- **`yf23_viewer`: the real-time renderer** for piloted flight (Gate 12). It loads the GLB model (tinygltf), draws a HUD, reads a joystick through GLFW, and replays logged flights with forces and control-surface motion.

Built only with `-DYF23_BUILD_ENGINE=ON` (presets `engine-dev` / `engine-rel`).

## Rule: after the CPU reference
Each GPU piece is written only after the CPU version it accelerates (in `physics/`) has passed its gate. The GPU version must pass the same tests, and must agree with the CPU reference within a tolerance justified from its precision. A test whose hardware is missing is reported as **skipped**, never as passed (`docs/research/METHODOLOGY.md` §7).

## Hardware tiers: use whatever the machine has
- **Device choice:** capability checks plus a short, cached micro-benchmark. "Discrete beats integrated" is not assumed. `device-report` prints what was found and what was chosen.
- **Ray tracing:** hardware ray queries (`VK_KHR_ray_query`) when present; otherwise a compute-shader BVH.
- **Precision:** fp64 when the device's fp64 is fast; otherwise mixed precision, with phases measured from a reference plane, within the stated error bound.
- **Memory and devices:** batch sizes follow the available VRAM; several GPUs split angle or case sweeps.
- **Performance reporting:** time, memory, agreement with the CPU result, and host↔device transfer cost, per device, in `docs/`.
- **The CPU side** uses a configurable thread pool with no oversubscription (BLAS threads are controlled), checks memory before large allocations, and writes checkpoints for long runs.

## Development PC (2026-12)
Vulkan sees only the Intel UHD 620 (Vulkan 1.2). The GTX 1050 needs a newer NVIDIA driver before the first GPU step (to be asked first). It has no ray-tracing hardware, so it will use the compute-shader BVH tier. See `docs/research/REGISTER.md` R-018.
