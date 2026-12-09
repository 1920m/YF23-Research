# blender/ — Blender tools

Blender is where the shape gets perfected and the results get shown. It is not where the physics runs.

`yf23_tools/` (a Blender add-on, Python, written as we go):
- export the refined YF-23 to GLB/OBJ for the C++ code, in the project body frame (x aft from the nose, y right, z up, metres)
- import solver results: colour the skin by pressure coefficient or radar hot-spots, draw lift and force arrows
- import a flight trajectory and animate the aircraft and its control surfaces for renders
