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
Matlab:
  - R2013a or newer. Tested with R2024a on Windows.

Windows:
  - Windows 10 or 11, 64-bit. No other requirement.

macOS:
  - Apple Silicon: macOS 12 or newer. Intel: macOS 10.15 or newer.
    No other requirement: the program finds its library with its rpath
    (@executable_path/../lib).
  - If macOS blocks the downloaded files ("cannot be opened", "killed"),
    remove the quarantine flag in a terminal, then try again:
      xattr -dr com.apple.quarantine ~/.brainstorm/plugins/gmsh
    (or the plugin folder selected in the Brainstorm preferences)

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
