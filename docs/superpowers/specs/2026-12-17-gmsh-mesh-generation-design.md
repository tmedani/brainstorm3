# Brainstorm mesh generation with gmsh — design

Date: 2026-12-17 · Branch: `bst_gmsh` (from `master` 84329cbc)

## Intent

Give Brainstorm a second, more controllable FEM mesh generator next to iso2mesh,
built on [gmsh](https://gmsh.info), and use it as the base for a new class of
head models: heads with **HD disc electrodes and gel** placed at the EEG channel
positions, for **TES (transcranial electrical stimulation) simulation**.

Why: iso2mesh only exposes a raw max tetra volume and a keep ratio, relies on
ray-cast region seeds that break on unusual geometries, and cannot build CAD-like
objects. gmsh gives physical element sizes in mm, graded refinement, several 3D
algorithms, quality optimisation, and the size-field machinery needed to resolve
electrode footprints on the scalp.

## Goals

**Phase 1 — gmsh as an iso2mesh-like option**
1. A `gmsh` plugin (category Anatomy) installable from the Brainstorm plugin menu,
   downloading the official gmsh SDK binary for the current OS.
2. Generate a labelled tetrahedral FEM mesh from nested BEM/tissue surfaces
   (same inputs as the iso2mesh methods), saved as a standard Brainstorm FEM file.
3. An interactive window to set the options, preview, and generate.
4. Options iso2mesh does not offer (see "Phase 1 options").
5. Surface remeshing with gmsh ("Remesh with gmsh...") for a single surface.
6. Refining an existing FEM mesh with gmsh ("Refine with gmsh...").
7. Same scripting path as other processes (a `process_*` usable in the pipeline).
8. Automated tests.

**Phase 2 — head models with HD disc electrodes for TES**
1. From a gmsh (or any) head FEM mesh and the subject's EEG channel file, add one
   disc electrode + gel layer per selected channel, as extra tissues
   `gel` and `electrode`, conformal with the scalp.
2. Store each electrode's contact (top) faces so a TES solver can inject current.
3. An interactive window to choose channels and electrode geometry, preview the
   montage on the head, and build the model.
4. Automated tests.

## Non-goals

- Removing or changing behaviour of any existing method (iso2mesh, brain2mesh,
  SimNIBS, ROAST, FieldTrip, Zeffiro). gmsh is added alongside.
- MRI segmentation. gmsh meshes from surfaces; segmentation stays with
  SimNIBS/brain2mesh/CAT12/FreeSurfer.
- The TES solver itself (current injection, field computation). Phase 2 produces
  the mesh and the electrode metadata a solver needs.
- Hexahedral meshing with gmsh.
- Booleans between surfaces (stay with iso2mesh `surfboolean`).

## Anti-goals (a failure even if it "works")

- Large edits scattered across core Brainstorm files. Core edits must be a few
  lines each (plugin entry, menu items, method list entry).
- A mesh whose element orientation, labels or tissue ordering differ from what
  DUNEuro / SimBio in Brainstorm expect (positive-volume tetras, labels 1..N,
  `TissueLabels` inner to outer).
- Electrodes that are not node-conformal with the scalp (gaps/overlaps).
- Silent failure: every gmsh error must surface with gmsh's log.

## Constraints

- MATLAB R2024a on the developer's machine (Windows 11); must also work on
  Linux and macOS (x64 and Apple silicon) and keep the existing plugin patterns.
- Communicate with gmsh through its **command-line binary** (`system()` call,
  `.geo` script + STL/MSH files in `bst_get('BrainstormTmpDir')`), not the
  Python/C API, so there is no Python or MEX dependency and it works in the
  compiled Brainstorm (`CompiledStatus = 2` if feasible).
- Read gmsh output with a **new small MSH 4.1 ASCII reader** in `bst_gmsh.m`
  (`ReadMsh`). The existing `external/other/mesh_load_gmsh4.m` parses the 4.0
  node layout and takes the entity dimension as region, so it is not used and is
  left untouched.
- **Nested shells only** (both phases): inputs must be closed surfaces strictly
  nested inside each other (BEM-like, or meshes produced by gmsh here). FEM meshes
  with side-by-side tissues (SimNIBS, brain2mesh, ROAST) are rejected up front by
  "Refine with gmsh" and "Add TES electrodes" with a clear message.
- **No iso2mesh dependency**: gmsh paths must run without the iso2mesh plugin.
  Orientation fix, orphan-node removal, nesting test and quality statistics are
  implemented locally; self-intersections are reported from gmsh's own errors.
- No change to existing FEM file format beyond adding an optional field in
  Phase 2 (`Electrodes`), which existing code must ignore safely.

## Approaches considered

### Phase 1 — how to drive gmsh
- **Command-line binary + `.geo` script (chosen).** Zero extra dependencies,
  works in compiled Brainstorm, same pattern as other external binaries
  (OpenMEEG, DUNEuro).
- Python API (`pip install gmsh`): richer, but needs a matching Python in
  MATLAB; rejected.
- C API via MEX: fastest, but per-OS build burden; rejected.

### Phase 2 — how to build electrodes (user picked **C**)
- **A. OpenCASCADE solids fused in gmsh.** Exact discs, but OCC booleans against
  a triangulated (STL) scalp are unreliable on real heads. Rejected.
- **B. Conformal electrode surfaces built in MATLAB, single gmsh tetra pass**
  (SimNIBS-like). Exact round footprints, but fragile surface surgery (cutting
  circles into the scalp, stitching) repeated for 64–256 channels. Rejected.
- **C. Refine under electrodes, then extrude from the scalp (chosen).**
  gmsh meshes the head with a size field shrinking elements under each channel
  (≈0.5–1 mm); the outer scalp faces inside each footprint are extruded along
  the normal into a gel layer and then an electrode layer (prisms split into
  tetras). Node-conformal by construction, no booleans, scales to any channel
  count; footprint edge is round to within the local element size.

## Design

### New files (all new, no rewrite of existing code)

| File | Role |
|---|---|
| `toolbox/process/functions/process_fem_mesh_gmsh.m` | Process + API: `Compute(iSubject, BemFiles, OPTIONS)`, `ComputeInteractive`, `GetDefaultOptions`, `RemeshSurface`, `RefineFem`. Writes `.geo`, runs gmsh, reads `.msh`, post-processes, saves FEM file. |
| `toolbox/anatomy/bst_gmsh.m` | Low-level helper: locate binary (`GetExe`), `Run(geoFile, args)` with log capture and error parsing, `WriteStl`, `ReadMsh`, `MeshQuality`. |
| `toolbox/gui/panel_femgmsh.m` | Interactive window for Phase 1. |
| `toolbox/process/functions/process_fem_electrodes.m` | Phase 2 process + API: `Compute(FemFile, ChannelFile, OPTIONS)`, `ComputeInteractive`. |
| `toolbox/gui/panel_femelectrodes.m` | Interactive window for Phase 2. |
| `toolbox/script/test_gmsh.m` | Tests (both phases, phase 2 section added in phase 2). |

Final file split inside these is left to the builder; the rule is "new files, not
edits to `process_fem_mesh.m`".

### Core edits (minimal)

1. `toolbox/core/bst_plugin.m` `GetList`: new `gmsh` entry in Anatomy, per-OS
   `URLzip` (gmsh SDK: `Windows64-sdk.zip`, `Linux64-sdk.tgz`,
   `MacOSX-sdk.tgz`, `MacOSARM-sdk.tgz`), `TestFile` = the gmsh executable,
   `URLinfo = 'https://gmsh.info'`, `ReadmeFile`, `AutoUpdate = 0`, pinned
   version. On Unix, `DownloadedFcn` restores the executable bit
   (`fileattrib(exe,'+x')` / `chmod +x`); no existing plugin does this, so it is
   new code inside the gmsh entry only.
2. `toolbox/tree/tree_callbacks.m`:
   - Surface popup (any selection of ≥1 surfaces, not read-only):
     "Generate FEM mesh (gmsh)..." next to "Generate FEM mesh";
     single surface: "Remesh with gmsh...".
   - FEM popup: "Refine with gmsh..." and (phase 2) "Add TES electrodes...".
3. `toolbox/process/functions/process_fem_mesh.m`: add `'gmsh'` to the method
   lists (four places: process option list ~l.63, validation ~l.163, dialog lists
   ~l.1388 and ~l.1404) and a `case 'gmsh'` that delegates to
   `process_fem_mesh_gmsh` and returns `node/elem/TissueLabels`, so the existing
   dialog and pipeline also offer gmsh. Note this path requires an MRI (the file
   calls `GetT1T2` and saves next to the T1); `process_fem_mesh_gmsh` itself does
   not, and saves in the subject's anatomy folder. These are the only edits to
   that file.
4. `toolbox/forward/panel_duneuro.m` (default conductivities by tissue name,
   ~l.487–507): add `gel` 0.3 S/m and `electrode` 5.9e7 S/m (Phase 2). Without
   it, unknown names fall back to the grey-matter value.

### Phase 1: meshing pipeline

1. **Inputs**: selected surfaces (or subject defaults inner skull/outer skull/
   scalp). Tissue labels and inner→outer sort reuse
   `process_fem_mesh('GetFemLabel', ...)` and the same sort as the iso2mesh path.
2. **Pre-checks** per surface: closed, manifold, no self-intersection
   (report and stop with a clear message; offer "Remesh with gmsh" as fix).
   Nesting check: each layer inside the next (sample vertices with
   `inpolyhd` / existing helper).
3. **Optional surface remeshing** (default on): each STL is reclassified
   (`ClassifySurfaces{angle,...}; CreateGeometry;`) and remeshed at its tissue
   size, preserving features above a feature angle.
4. **Volume definition**: one `Surface Loop` per layer; volume *k* = loop *k*
   minus loop *k−1*; `Physical Volume(k)` tagged with tissue index *k*. This
   replaces iso2mesh's ray-cast seeds.
5. **Sizing**: global size (mm), per-tissue size, optional graded refinement
   (Distance + Threshold fields) from a chosen surface (e.g. cortex, or any
   `Other` surface such as SEEG contacts) with min size, max size, distance range.
6. **3D algorithm**: HXT (default: on the ICBM152 head it was the fastest and produced no flat elements), Delaunay, Frontal (Netgen-style).
7. **Optimisation**: `Mesh.Optimize`, `Mesh.OptimizeNetgen`, number of passes,
   quality threshold.
8. **Order**: first order (default) or second order (exported as an extra
   `.msh` only; Brainstorm FEM file stays first order, since current solvers use
   P1 — second-order is for external use).
9. **Threads**: `General.NumThreads`.
10. **Post-processing**: remove unused nodes, enforce positive orientation
    (iso2mesh `meshreorient` equivalent implemented locally so phase 1 does not
    require iso2mesh), labels 1..N, `TissueLabels` inner→outer, coordinates in
    meters (Brainstorm SCS). Comment: `FEM %dV (gmsh, %d layers)`;
    file name `tess_fem_gmsh_%dV.mat`; history records all options.
11. **Optional exports**: `.msh` copy saved next to the FEM file when asked.
12. **Quality report** after generation: per tissue element count, volume,
    min/mean quality (normalised radius ratio / gamma), histogram figure, computed
    by `bst_gmsh('MeshQuality')` (not `tess_meshstats`, which needs iso2mesh).

### Phase 1 options (defaults)

| Option | Default | iso2mesh equivalent |
|---|---|---|
| Global element size (mm) | 3 | MaxVol (indirect) |
| Per-tissue size (mm) | brain 3.5, csf 2.5, skull 2.5, scalp 3.5 | — |
| Graded refinement from surface | off; min 1 mm, max = global, 2–20 mm | — |
| Remesh input surfaces | on, feature angle 40° | — |
| 3D algorithm | HXT | TetGen only |
| Optimise (gmsh / Netgen) | on / off, 1 pass | — |
| Element order | 1 | — |
| Threads | number of cores | — |
| Export .msh | off | — |

### Phase 1: interactive window (`panel_femgmsh`)

Opened from "Generate FEM mesh (gmsh)..." with the selected surfaces.

```
┌ Generate FEM mesh (gmsh) ───────────────────────────────┐
│ Layers (inner → outer)          Label     Size (mm)     │
│  1  bem_inner_skull_1922V       [brain ▾] [2.0 ]        │
│  2  bem_outer_skull_1922V       [skull ▾] [2.5 ]        │
│  3  bem_head_1922V              [scalp ▾] [3.0 ]        │
│                                         [↑] [↓]        │
│ Global size (mm) [3.0]   Remesh surfaces [x] angle [40] │
│ Refine near [cortex_15000V ▾] [ ] min [1] dist [2–20]   │
│ Algorithm [HXT ▾]       Optimise [x] Netgen [ ] passes 1│
│ Order [1 ▾]  Threads [8]  Export .msh [ ]               │
│ Estimated elements: ~420k                               │
│            [Preview surfaces]  [Generate]  [Cancel]     │
└─────────────────────────────────────────────────────────┘
```

- Preview: displays the input (remeshed if enabled) surfaces in one figure,
  coloured by tissue, with nesting/closure check results.
- Estimate: Σ tissue volume / (size³/6√2) per tissue, shown live.
- Generate: runs in Brainstorm's progress bar with gmsh's log streamed to the
  command window; on success the FEM mesh opens in the 3D viewer
  (`view_surface_fem`) and the quality report is shown.
- Builder chooses Java Swing (like `panel_femname`) or a MATLAB `uifigure`,
  matching existing panels; Swing is preferred for consistency.

### Phase 1: surface remesh / FEM refine

- **Remesh with gmsh...**: one surface → asks target size (mm) and feature angle
  → new surface file `<name>_gmsh_<N>V` added to the subject. Existing
  "Remesh..." (iso2mesh) is untouched.
- **Refine with gmsh...**: FEM file → extracts tissue boundary surfaces, re-runs
  the Phase 1 pipeline with smaller sizes (global factor or per-tissue sizes,
  optional refinement surface). Output is a new FEM file; existing
  `process_fem_refine` is untouched.

### Phase 2: TES electrodes (approach C)

**Inputs**: a head FEM file (scalp = outermost tissue), the subject's EEG channel
file (the study's default channel file, chooser if several), channel selection.

**Electrode geometry options (defaults, HD disc):**

| Option | Default |
|---|---|
| Electrode shape | disc (ring = inner/outer radius, later) |
| Electrode radius | 6 mm (12 mm Ø) |
| Gel radius | same as electrode (option: larger) |
| Gel thickness | 2 mm |
| Electrode thickness | 1 mm |
| Footprint element size | 0.75 mm |
| Channels | all EEG channels (selectable list) |

**Pipeline:**
1. Project each channel position onto the scalp boundary (nearest point on the
   outer boundary surface); normal = area-weighted average of face normals within
   the radius.
2. Re-mesh the head with gmsh adding Distance+Threshold size fields around each
   projected point (size = footprint size within radius + 2 mm, growing to the
   tissue size). Reuses the Phase 1 pipeline with extra size fields.
   The tissue boundary surfaces of the input FEM are extracted and re-meshed
   (nested shells only). **The result is a new FEM file; the source file is never
   modified.** Conductivity tensors (`FemMat.Tensors`) are not carried over: if
   the source has them, warn the user that they must be recomputed.
3. For each electrode, select outer scalp boundary triangles whose centroid lies
   within the gel radius (geodesic-ish: within radius and on the same side as the
   normal). Check overlap between electrodes; stop with a message listing
   overlapping channels.
4. Extrude the selected patch along smoothed vertex normals: layer 1 (gel)
   thickness `tg`, layer 2 (electrode) thickness `te`, each split into ≥1 prism
   layers (sub-layers so element aspect stays reasonable), prisms split into 3
   tetras with a consistent diagonal rule so neighbouring prisms conform.
5. Append nodes/elements; tissues `gel` and `electrode` appended to
   `TissueLabels` (one tissue each, shared by all electrodes).
6. Target solver: **DUNEuro through Brainstorm**. Store `FemMat.Electrodes`
   (struct array): `Name` (channel name), `Center`, `Normal`, `Radius`,
   `ContactFaces` (N×3 node indices of the top triangles, i.e. the surface where
   current is injected), `GelElements`, `ElectrodeElements` (element indices).
   Option "one tissue label per electrode" (default off): instead of shared
   `gel`/`electrode`, appends `gel_<chan>`/`elec_<chan>` labels, for export to
   tools that need per-electrode tags (SimNIBS-style). Optional field: existing loaders must ignore it
   (verify `in_tess_bst`/`bst_save`/viewer do not strip or choke on it; if they
   strip it, store it in a companion struct inside the same file).
7. Save new FEM file `<name>_tes<N>elec`, comment `FEM ... + <N> TES electrodes`.
8. Default conductivities when tensors are computed: gel 0.3 S/m,
   electrode 5.9e7 S/m (ROAST defaults). Builder locates where Brainstorm maps
   tissue labels to default conductivities and adds these two labels with a
   minimal edit.

**Interactive window (`panel_femelectrodes`)**: channel list with check boxes
(all / none / by name pattern), geometry fields, "Preview" shows the head with
electrode discs drawn at the projected positions (no meshing), "Build" runs the
pipeline and opens the result with electrodes coloured.

### Error handling

- gmsh missing → `bst_plugin('Install','gmsh',isInteractive)` as other methods.
- gmsh non-zero exit or "Error" lines → raise with the last 30 log lines and the
  path of the temp `.geo` for reproduction (temp dir kept on failure).
- Topology problems (open, intersecting, non-nested surfaces) caught before gmsh.
- Electrode overlap, channels outside scalp, missing channel file → clear message.

### Testing (`test_gmsh.m`)

Synthetic (no tutorial data needed, run first):
1. Plugin installs, `bst_gmsh('GetExe')` runs `gmsh -version`.
2. Three nested spheres (r = 70/80/90 mm) → mesh: labels 1..3, all tetra volumes
   > 0, per-tissue volume within 3 % of analytic shell volume, no orphan nodes.
3. Per-tissue sizes honoured (mean edge length per tissue within ±30 % of target).
4. Graded refinement: elements near the refinement surface smaller than far ones.
5. Each algorithm (Delaunay, HXT, Frontal) succeeds on spheres.
6. Remesh a sphere surface: closed, manifold, target edge length ±30 %.
7. Non-nested / open surface input → clear error, no crash.
Real data (if the tutorial protocol exists or can be created from the
`sample_introduction`/FEM tutorial dataset):
8. Default BEM (3 layers) → gmsh mesh; compare element count/quality with
   iso2mesh run on the same input (report only).
Phase 2:
9. Sphere head + 4 synthetic channels → 4 electrodes, gel/electrode tissues
   present, every electrode node on the scalp patch shared with the scalp
   (conformity), contact faces on top, positive volumes, gel volume ≈
   π r² tg within 10 %.
10. Overlapping electrodes → clear error.
11. Real head + standard 10-10 cap subset (e.g. 4x1 HD montage around C3).

Finally, Codex is asked to run `test_gmsh` headless (`matlab -batch`) with a
complete brief and report failures.

## Decided by the user
- gmsh is a separate plugin like iso2mesh; installable and then usable.
- Interactive mesh generation through right-click menus.
- Minimal changes to core code; nothing existing removed.
- Phase 2 purpose: TES simulation with HD disc electrodes + gel at EEG channel
  positions; approach C.
- Two phases; Phase 1 first.
- Tests, then a Codex test run.
- Nested shells only; other meshes rejected with a clear message.
- Phase 2 writes a new re-meshed FEM file (source untouched), warns if tensors
  are lost.
- Phase 2 target solver: DUNEuro in Brainstorm; shared `gel`/`electrode`
  tissues with per-electrode contact faces, plus an optional per-electrode-label
  mode.

## My calls (correct me)
- Command-line gmsh, not Python/MEX.
- Surface remesh + FEM refine included in Phase 1; booleans not.
- Default sizes and electrode dimensions in the tables above.
- New MSH 4.1 reader instead of `mesh_load_gmsh4.m`.
- gmsh paths independent of iso2mesh (own quality stats and orientation fix).
- Synthetic tests call `process_fem_mesh_gmsh` directly (no MRI needed).
- Conductivity defaults gel 0.3 S/m, electrode 5.9e7 S/m.
- Second-order elements only as `.msh` export.

## Left to the builder
- Exact gmsh version to pin (latest stable at implementation time; verify SDK URLs).
- Internal function split, `.geo` details, MSH reader choice.
- Swing vs uifigure (prefer Swing to match existing panels).
- Prism-to-tetra diagonal rule implementation.
