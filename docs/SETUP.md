# Setup — the tools behind the YF-23 project

What is installed, which version, where it came from, and why we need it. Recorded on 2026-12-09 on Windows 11. Rules used: official sources only, winget where possible, nothing installed system-wide that isn't needed.

## Tools

| Tool | Version | Source | Why we use it |
|---|---|---|---|
| Git | 2.53.0 | git-scm.com (was installed) | Version control; pushes go to `github.com/1920m/YF23-Research` |
| CMake | 4.3.2 | cmake.org (was installed) | Reads `CMakePresets.json` and generates the build |
| Ninja | 1.13.2 | winget `Ninja-build.Ninja` (official GitHub release, user install) | The build runner the presets ask for (`"generator": "Ninja"`) |
| MSVC | 14.44 (VS Build Tools 2022, 17.14) | Microsoft (was installed) | The C++20 compiler |
| vcpkg | tool 2026-11-30, ports `cdf9806d22` (2026-12-09) | github.com/microsoft/vcpkg in `C:\vcpkg` (was installed; updated, see below) | Fetches and builds the C++ libraries listed in `vcpkg.json` |
| Python | 3.11.1 | python.org (was installed) | Figures, geometry prep, prototypes (`scripts/`) |
| uv | 0.13.13 | astral.sh official installer | Makes `.venv`, installs Python packages, runs the Blender MCP server (`uvx`) |
| Node.js | 24.11.1 (LTS line) | winget `OpenJS.NodeJS.24` (was installed) | Runs Sculta through `npx` |
| Blender | 5.0.1 | winget `BlenderFoundation.Blender` (was installed) | Perfecting the shape and showing results |
| OpenVSP | 3.57.1, Python 3.11 build | openvsp.org (zip; there is no installer or winget package) | Parametric geometry and the VSPAERO solver, as a cross-check |
| MCP for Blender | 2.5.2 (pinned) | PyPI `mcp-for-blender` = github.com/ahujasid/blender-mcp | Lets Claude Code look at and drive Blender |
| Sculta | 0.4.6 (pinned) | npm `sculta-3d` = github.com/wrong-nebula/sculta | Headless solid modelling with watertightness checks, for test parts |

## C++ build

1. Open **Developer PowerShell for VS 2022** from the Start menu. It is ordinary PowerShell with the MSVC compiler (`cl`) and the Windows SDK added to PATH; a normal PowerShell can't find the compiler.
2. Go to the repo and run the presets:

```powershell
cd C:\Users\CondorS\YF23-Research\YF23-Research
cmake --preset core-dev
cmake --build --preset core-dev
ctest --preset core-dev
```

`cmake --preset core-dev` finds vcpkg through the user environment variable `VCPKG_ROOT=C:\vcpkg`. In manifest mode, vcpkg reads `vcpkg.json` and builds the libraries into `build/core-dev/vcpkg_installed/`. The first configure compiles them (about 14 minutes here); after that vcpkg reuses its binary cache in `%LOCALAPPDATA%\vcpkg\archives`.

Libraries vcpkg built for `x64-windows`:

| Library | Version | Note |
|---|---|---|
| Catch2 | 3.16.1 | Unit tests; static library only |
| Eigen | 5.0.1 | Linear algebra. Major version 5, the successor to 3.4; the API we need is the same |
| spdlog / fmt | 1.17.0 / 12.2.1 | Logging |
| nlohmann-json | 3.12.0 | Reads `yf23_specs.json` |
| tinygltf | 3.0.0 | Loads the GLB model; header-only. Ships both `tiny_gltf.h` (v2 API) and `tiny_gltf_v3.h` |
| stb | 2026-08-02 | Image loading, used by tinygltf |

Compiler: MSVC 19.44 (toolset 14.44.35207), detected by CMake inside the Developer PowerShell.

### Library versions are pinned (`builtin-baseline`)

`vcpkg.json` has `"builtin-baseline": "cdf9806d…"`: the vcpkg commit whose port versions this project uses. Without it, the libraries you get depend on whatever state the shared `C:\vcpkg` folder happens to be in. To move to newer libraries on purpose: update `C:\vcpkg` (`git pull`, then `bootstrap-vcpkg.bat -disableMetrics`), run `vcpkg x-update-baseline` in the repo, configure again, and commit the new baseline.

Why this was added: the first configure failed. vcpkg downloaded tinygltf 3.0.0 from GitHub and the file's SHA-512 didn't match the hash in the old `C:\vcpkg` ports (from 2026-04-29). That is vcpkg refusing a file it hasn't been told to expect, and it is the right thing to do. The tinygltf archive had changed after its release, and vcpkg recorded the new hash on 2026-08-06 (commit `2bc124dac8`, "[tinygltf] Fix out-dated hash"). The file we downloaded matched that new hash exactly. The fix was to update `C:\vcpkg` to current master (a clean fast-forward; it had no local changes) and pin the baseline.

## Python

`.venv/` in the repo (git-ignored) uses the installed Python 3.11 and the pinned packages in `scripts/requirements.txt`. To rebuild it from scratch:

```powershell
uv venv --python 3.11 --python-preference only-system .venv
uv pip install --python .venv\Scripts\python.exe -r scripts\requirements.txt
```

Run scripts with the venv's Python directly, which needs no activation (and so no change to PowerShell's script policy):

```powershell
.venv\Scripts\python.exe scripts\prototypes\yf23_aero.py
```

`--python-preference only-system` stops uv from downloading a second Python 3.11. Checked after install: aerosandbox 4.2.10, jsbsim 1.3.3 and trimesh 5.2.3 import cleanly.

## OpenVSP

Unzipped to `%LOCALAPPDATA%\Programs\OpenVSP-3.57.1-win64\`. Start the GUI with `vsp.exe`; the solver is `vspaero.exe` beside it. It is not on PATH. The `python\` folder inside holds the OpenVSP Python API for Python 3.11, if we want to script it later.

## MCP servers (Claude Code)

Both are defined at project scope in `.mcp.json`. Claude Code reads that file when it starts, and asks once to approve project servers.

### blender

- **Server:** `uvx mcp-for-blender@2.5.2`, started by Claude Code. It uses uvx by its full path (`${USERPROFILE}/.local/bin/uvx.exe`) so it is always the official uv. Never start it by hand in a terminal.
- **Add-on:** `uvx mcp-for-blender@2.5.2 install-addon` copied `blender_mcp.py` to `%APPDATA%\Blender Foundation\Blender\5.0\scripts\addons\`. Keep the add-on and the server on the same version.
- **Enable once:** Blender → Edit → Preferences → Add-ons → search "MCP" → tick **Interface: MCP for Blender**. In its settings, **Allow Telemetry** must be off (it is off by default). Preferences save automatically unless you turned that off (then ☰ → Save Preferences).
- **Connect:** in the 3D viewport press **N** → **MCP for Blender** tab → **Connect to MCP server**. With **Auto-Start Server** on (the default) Blender connects by itself when it opens, on `localhost:9876`.
- **Telemetry off, twice:** the add-on's "Allow Telemetry" box (default off), and `BLENDER_MCP_DISABLE_TELEMETRY=true` in `.mcp.json` for the server.
- **Updating:** change the version in `.mcp.json`, run `uvx mcp-for-blender@<new> install-addon`, restart Blender.

### sculta

- **Server:** `cmd /c npx -y -p sculta-3d@0.4.6 sculta-mcp`. Nothing is installed globally: npx fetches that exact version into its cache. On Windows, Claude Code needs the `cmd /c` wrapper to start `npx`.
- **Tools it gives Claude:** `eval`, `inspect`, `tx`, `export`.
- **Smoke test** (passed): a 4 × 2 × 0.4 m plate with one 0.5 m-radius hole, `--strict`, exported to GLB and PNG. It reported watertight (`WT=ok NM=0 B=0`), genus `g=1` (one hole) and volume 2.888 m³, against 3.2 − π·0.5²·0.4 = 2.886 m³ by hand (the hole is a polygon, slightly smaller than a true circle).

```powershell
npx -y sculta-3d@0.4.6 eval --strict --unit m --out plate.glb --render plate.png plate.sculta
```

- **Updating:** `npm view sculta-3d version`, then change the pin in `.mcp.json`.

### Reconnecting

- In Claude Code, `/mcp` lists the servers and their status; pick one to reconnect it.
- **blender** only works while Blender is open with the add-on connected. After restarting Blender, check the N-panel tab says "Connected", then reconnect `blender` in `/mcp`.
- After editing `.mcp.json`, restart Claude Code (`claude --continue` resumes the conversation).

## What changed on this PC outside the repo

- User environment variable `VCPKG_ROOT = C:\vcpkg`.
- User PATH: `%USERPROFILE%\.local\bin` added at the front (by the uv installer). This also makes `claude` runnable from any terminal. Ninja's winget folder added at the end.
- New programs: uv (`%USERPROFILE%\.local\bin`), Ninja (winget, user scope), OpenVSP (`%LOCALAPPDATA%\Programs`). Nothing needed admin rights.
- `C:\vcpkg` moved from 2026-04-29 to 2026-12-09 master, and its tool re-bootstrapped to 2026-11-30 (metrics still disabled). Other projects using `C:\vcpkg` without a `builtin-baseline` will get the newer library versions the next time they configure. vcpkg also keeps its own helper tools (CMake 4.4.5, 7-Zip, PowerShell 7) in `C:\vcpkg\downloads\tools`; nothing was added to PATH.
- Blender add-on file `blender_mcp.py` in Blender 5.0's user add-ons folder.
- Caches: vcpkg (`%LOCALAPPDATA%\vcpkg\archives`), uv and npm.
- The OpenVSP zip is still in `Downloads\OpenVSP-3.57.1\` and can be deleted.

## Known gaps

- `scripts/prototypes/yf23_aero.py` loads `data/yf23/geometry/yf23_voxels_20mm.npz`, which no script in the repo writes. It stops there, after drawing the three-view.
- Node 24 is in maintenance LTS; the current active LTS is 26.15. It was left alone: Node wasn't missing, and replacing it would change the Node that everything else on this PC uses. `winget install --id OpenJS.NodeJS.LTS -e` would move to 26.
- Another app's older `uv` lives in `%LOCALAPPDATA%\hermes\bin`. New terminals find the official one first; check with `where.exe uv`.
