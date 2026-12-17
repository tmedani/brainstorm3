GMSH PLUGIN FOR BRAINSTORM
==========================

Gmsh is a three-dimensional finite element mesh generator.
Website: https://gmsh.info
Authors: Christophe Geuzaine and Jean-Francois Remacle
License: GNU General Public License (GPL) version 2 or later

If you use gmsh in your work, please cite:
C. Geuzaine and J.-F. Remacle. Gmsh: a three-dimensional finite element mesh
generator with built-in pre- and post-processing facilities.
International Journal for Numerical Methods in Engineering 79(11), pp. 1309-1331, 2009.

In Brainstorm, gmsh generates tetrahedral FEM head meshes from nested surfaces
(e.g. inner skull, outer skull, head), as an alternative to iso2mesh.
The existing methods (iso2mesh, brain2mesh, SimNIBS, ROAST, FieldTrip, Zeffiro)
are not modified.


INSTALLATION
------------
The plugin is downloaded automatically the first time it is needed, or from
the Brainstorm menu: Plugins > Anatomy > gmsh > Install.
From a script:  bst_plugin('Install', 'gmsh')

The plugin is the official gmsh SDK, version 4.15.2 (about 40 Mb):
  Windows 64-bit:              gmsh-4.15.2-Windows64-sdk.zip
  Linux 64-bit (x86_64):       gmsh-4.15.2-Linux64-sdk.tgz
  macOS Intel:                 gmsh-4.15.2-MacOSX-sdk.tgz
  macOS Apple Silicon (M1+):   gmsh-4.15.2-MacOSARM-sdk.tgz
Brainstorm calls the program bin/gmsh (bin/gmsh.exe on Windows), which loads
the library in lib/. Python, Julia or a C++ compiler are NOT needed.


REQUIREMENTS
------------
Windows:
  - Windows 10 or 11, 64-bit. No other requirement.

macOS:
  - macOS 11 or newer. No other requirement: the program finds its library
    with its rpath (@executable_path/../lib).
  - If macOS blocks the downloaded files ("cannot be opened", "killed"),
    remove the quarantine flag in a terminal, then try again:
      xattr -dr com.apple.quarantine ~/.brainstorm/plugins/gmsh

Linux:
  - x86_64, glibc >= 2.23 and libstdc++ from GCC >= 5
    (e.g. Ubuntu >= 16.04, Debian >= 9, RHEL/Rocky/Alma >= 8).
  - The following system libraries, present on most desktop installations but
    often missing on servers, clusters and containers:
      libGLU, libXft, libgomp (OpenMP), libXcursor, libXinerama, fontconfig
    Ubuntu/Debian:
      sudo apt install libglu1-mesa libxft2 libgomp1 libxcursor1 libxinerama1 libfontconfig1
    Fedora/RHEL/Rocky/Alma:
      sudo dnf install mesa-libGLU libXft libgomp libXcursor libXinerama fontconfig
  - No display is needed: gmsh runs without graphical interface (-nopopup).
  - Brainstorm runs gmsh with LD_LIBRARY_PATH set to the plugin lib/ folder
    only, so the libraries distributed with Matlab are not loaded by gmsh.

If gmsh cannot start, the error message names the missing library and gives
the command to install it.


USAGE
-----
Interactive (right-click in the database explorer):
  - Selected BEM surfaces > Generate FEM mesh (gmsh)...
      Opens the gmsh window: tissue label and element size of each layer,
      surface remeshing, graded refinement near a surface (smaller elements
      up to a given distance, tissue sizes unchanged beyond it), 3D algorithm,
      optimization, number of threads, preview of the surfaces, estimated
      number of elements.
  - Generate FEM mesh > method "Gmsh": opens the same window.
  - Any surface > Remesh with gmsh...: regular surface at a given element size.
  - FEM mesh > Refine with gmsh...: re-mesh with a factor applied to the
    current element size of each tissue (0.5 = elements twice smaller).
    Tetrahedral, nested-shell meshes only, in any tissue order; DTI
    conductivity tensors are not kept.

Script (process "Generate FEM mesh (gmsh)"):
  bst_process('CallProcess', 'process_fem_mesh_gmsh', [], [], ...
      'subjectname', 'Subject01', ...
      'globalsize',  3.5, ...                              % Element size of the tissues not listed below (mm)
      'tissuesizes', 'brain=3.5, csf=2.5, skull=2.5, scalp=3.5', ...
      'remesh',      1, ...                                % Remesh the input surfaces
      'algorithm',   'hxt', ...                            % 'hxt', 'delaunay' or 'frontal'
      'exportmsh',   0);                                   % Also save the .msh file
Or the existing process "Generate FEM mesh" with 'method', 'gmsh': default
gmsh options (the iso2mesh option 'maxvol' is ignored, with a warning). This
process requires a T1 MRI in the subject, as for the other methods.

Inputs: closed, nested surfaces (each surface strictly inside the next one),
e.g. the output of "Generate BEM surfaces". Intersecting surfaces are
rejected with an explicit message: use iso2mesh-2026 or brain2mesh for them.
If the remeshed surfaces intersect (very thin layers), the original surfaces
are used and a warning is displayed.


DEFAULT OPTIONS AND CHOICES
---------------------------
  - 3D algorithm: HXT. On the ICBM152 head (3 layers), HXT produced 516k
    elements in about 30 s with no flat elements (minimum quality 0.06-0.13
    per tissue), while Delaunay produced 598k elements in 73 s with 12 flat
    elements (minimum 0.0004). Delaunay follows the requested element sizes
    and the graded refinement more closely.
  - Element size (mm): brain 3.5, csf 2.5, skull 2.5, scalp 3.5, white/gray 3.
    The mean edge length is about 1.3 times the requested size.
  - Surfaces are remeshed with gmsh before meshing the volume. If a surface
    cannot be remeshed while preserving its sharp edges, it is remeshed
    without them, or used as is, with a warning.


TESTS
-----
  test_gmsh('C:/tmp/test_gmsh', 'all')
Creates a temporary database in the sub-folder "brainstorm_db_test_gmsh" of the
given folder. This sub-folder is deleted at the next run only if it was created
by test_gmsh; the tests stop if a protocol named "TestGmsh" exists elsewhere.
Your Brainstorm preferences (database folder, list of protocols) are restored
at the end.
