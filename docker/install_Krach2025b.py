#!/usr/bin/env python3

# 
# This installs the module Krach2025b and its dependencies.
# The exact revisions used are listed in the table below.
# However, note that this script may also apply further patches.
# If so, all patches are required to be the current folder, or,
# in the one that you specified as argument to this script.
# 
# 
# |      module name      |      branch name       |                 commit sha                 |         commit date         |
# |-----------------------|------------------------|--------------------------------------------|-----------------------------|
# |  dune-localfunctions  |  origin/releases/2.10  |  ddbf693b5f9c867b2d58d418fe130bbe92c06a99  |  2025-06-27 05:40:52 +0000  |
# |       dune-istl       |  origin/releases/2.10  |  21c67275b17e93918365177f93f42e4aaa9afd23  |  2025-02-03 09:13:05 +0000  |
# |     dune-geometry     |  origin/releases/2.10  |  5673e95ac364ad3498aed9eaf65e0d224384d15a  |  2024-09-04 16:39:39 +0000  |
# |         dumux         |  origin/releases/3.10  |  3e151aebf005bf500c0d0e05563c0e8c41583eef  |  2025-05-13 14:17:31 +0000  |
# |       dune-grid       |  origin/releases/2.10  |  954436b88247e904628ec4d7c8bb7b2eaac08900  |  2024-10-22 15:31:40 +0000  |
# |      dune-common      |  origin/releases/2.10  |  fa09b5bd31efa38cc051e22717b0d259de5ae8a1  |  2025-06-03 21:04:17 +0000  |
# |      dune-spgrid      |  origin/releases/2.10  |  f107783846a526390eace9e59449cf9c6b283d24  |  2024-09-05 11:31:55 +0200  |
# |      dune-subgrid     |  origin/releases/2.10  |  e71cc9c2514356c7cd989f0c13661f10c37c58df  |  2024-11-05 17:33:21 +0000  |
# |    pseudo3D_stokes    |      origin/main       |                                            |                             |

import os
import sys
import subprocess

top = "DUMUX_Krach2025b"
os.makedirs(top, exist_ok=True)


def runFromSubFolder(cmd, subFolder):
    folder = os.path.join(top, subFolder)
    try:
        subprocess.run(cmd, cwd=folder, check=True)
    except Exception as e:
        cmdString = ' '.join(cmd)
        sys.exit(
            "Error when calling:\n{}\n-> folder: {}\n-> error: {}"
            .format(cmdString, folder, str(e))
        )


def installModule(subFolder, url, branch, revision):
    # targetFolder = url.split("/")[-1]
    # print("targetFolder: ", targetFolder)
    # if targetFolder.endswith(".git"):
    #     targetFolder = targetFolder[:-4]
    # print("targetFolder: ", targetFolder, "\tsubFolder: ", subFolder)
    if not os.path.exists(subFolder):
        if subFolder == 'pseudo3D_stokes':
            cwd = os.getcwd()
            os.chdir(top)
            os.system(f'git clone --recurse-submodules {url}')
            # runFromSubFolder(['git', 'clone --recurse-submodules', url, subFolder], '.')
            os.chdir(subFolder)
            os.system('git submodule foreach --recursive git checkout main')
            os.chdir(cwd)
        else:
            runFromSubFolder(['git', 'clone', url, subFolder], '.')
            runFromSubFolder(['git', 'checkout', branch], subFolder)

        if subFolder != "pseudo3D_stokes":
            runFromSubFolder(['git', 'reset', '--hard', revision], subFolder)
    else:
        print(
            f"Skip cloning {url} since target '{subFolder}' already exists."
        )


def applyPatch(subFolder, patch):
    sfPath = os.path.join(top, subFolder)
    patchPath = os.path.join(sfPath, 'tmp.patch')
    with open(patchPath, 'w') as patchFile:
        patchFile.write(patch)
    runFromSubFolder(['git', 'apply', 'tmp.patch'], subFolder)
    os.remove(patchPath)

print("Installing dune-localfunctions")
installModule("dune-localfunctions", "https://gitlab.dune-project.org/core/dune-localfunctions.git", "origin/releases/2.10", "ddbf693b5f9c867b2d58d418fe130bbe92c06a99", )

print("Installing dune-istl")
installModule("dune-istl", "https://gitlab.dune-project.org/core/dune-istl.git", "origin/releases/2.10", "21c67275b17e93918365177f93f42e4aaa9afd23", )

print("Installing dune-geometry")
installModule("dune-geometry", "https://gitlab.dune-project.org/core/dune-geometry.git", "origin/releases/2.10", "5673e95ac364ad3498aed9eaf65e0d224384d15a", )

print("Installing dumux")
installModule("dumux", "https://git.iws.uni-stuttgart.de/dumux-repositories/dumux.git", "origin/master", "ad8bd554ce7902a60dbd27393a5fcf029bcac3a8", )

print("Installing dune-grid")
installModule("dune-grid", "https://gitlab.dune-project.org/core/dune-grid.git", "origin/releases/2.10", "954436b88247e904628ec4d7c8bb7b2eaac08900", )

print("Installing dune-common")
installModule("dune-common", "https://gitlab.dune-project.org/core/dune-common.git", "origin/releases/2.10", "fa09b5bd31efa38cc051e22717b0d259de5ae8a1", )

print("Installing dune-spgrid  ")
installModule("dune-spgrid", "https://gitlab.dune-project.org/extensions/dune-spgrid.git", "origin/releases/2.10", "f107783846a526390eace9e59449cf9c6b283d24", )

print("Installing dune-subgrid")
installModule("dune-subgrid", "https://gitlab.dune-project.org/extensions/dune-subgrid.git", "origin/releases/2.10", "e71cc9c2514356c7cd989f0c13661f10c37c58df", )

print("Installing pseudo3D_stokes")
installModule("pseudo3D_stokes", "https://git.iws.uni-stuttgart.de/krachdd/pseudo3D_stokes.git", "origin/main", "", )

print("Configuring project")
runFromSubFolder(
    ['./dune-common/bin/dunecontrol', '--opts=./dumux/cmake.opts', 'all'],
    '.'
)
