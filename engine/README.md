# engine/ — `yf23_engine` (Vulkan 1.3)

Real-time renderer and GPU compute, reusing the Sgr A* engine pattern (`vk/` context, descriptors, pipelines; GLSL compute shaders).

Planned uses:
- **RCS ray tracing:** shooting-and-bouncing rays against the YF-23 mesh on the GPU, checked against the CPU physical-optics code in `physics/em`.
- **Flight replay:** load the GLB model (tinygltf), play back trajectories from the flight simulator, with force vectors and control-surface motion.

Built only with `-DYF23_BUILD_ENGINE=ON` (presets `engine-dev` / `engine-rel`).
