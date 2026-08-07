[![image](https://zenodo.org/badge/DOI/10.5281/zenodo.21820808.svg)](https://doi.org/10.5281/zenodo.21820808)
# Phase Mask Extension
- **Phase Mask Extension Authors:** René Zandomeni, Thomas Seifert  
- **Organization:** [IDEeP](https://www.hs-offenburg.de/forschung/institute/ideep) /
  [Offenburg University of Applied Sciences](https://www.hs-offenburg.de/en), Germany

This repository is a development fork of the original
[Kanapy](https://github.com/ICAMS/Kanapy) project developed at
ICAMS / Ruhr University Bochum.

This fork of Kanapy v6.5.3 includes an additional Phase Mask workflow
for generating multiphase synthetic microstructures with prescribed
spatial phase distributions.

The extension introduces phase mask aware particle initialization and
voxelization while preserving the original Kanapy workflow.

If no phase mask is provided, Kanapy behaves unchanged.

For a detailed description of the Phase Mask methodology, implementation
details, and usage examples, see:

[Phase Mask Extension Documentation](#phase-mask-based-microstructure-generation-extension-for-kanapy-documentation-phase_mask_handler)

## Phase Mask Extension Version history
- v6.5-phase-mask.0: Initial release of the Phase Mask extension for Kanapy v6.5.3, including phase-mask-aware particle initialization and voxelization. 

## Citation of the Phase Mask extension:
The preferred way to cite the Phase Mask extension is:
``` bibtex
@article{Zandomeni2026,
    doi = {10.5281/zenodo.21820808},
    url = {https://doi.org/10.5281/zenodo.21820808},
    author = {Rene Zandomeni and Thomas Seifert},
    title = {Kanapy Phase Mask Extension: Phase-masked synthetic microstructure generation},
    journal = {Zenodo},
    year = {2026}
    }
```

## Examples

The Kanapy Phase Mask Extension comes with one example [phase_mask.py](../examples/phasemask/phase_mask.py) in the [examples](../examples/phasemask) folder. The example demonstrates the generation of a two-phase duplex steel microstructure with a prescribed phase distribution using a [phase mask array](../examples/phasemask). In the example folders three different phase mask arrays are included of three different heat treatments of a duplex stainless steel ([1050°C](../examples/phasemask/1050_duplex_phase_mask.npy), [1150°C](../examples/phasemask/1150_duplex_phase_mask.npy), [1250°C](../examples/phasemask/1250_duplex_phase_mask.npy)) with varying ferritic volume fractions. 

The example can be run with the following command:

```bash
python ./examples/phasemask/phase_mask.py
```



## Documentation
For detailed information about the implementation, see:

- [Phase Mask Extension Documentation](#phase-mask-based-microstructure-generation-extension-for-kanapy-documentation-phase_mask_handler)

For the original Kanapy project, see:

- [Kanapy Documentation](https://icams.github.io/Kanapy/)
- [Original Kanapy Repository](https://github.com/ICAMS/Kanapy)

## Related works and applications

## Licenses
The Phase Mask extension follows the original Kanapy licensing model.

<a rel="license" href="https://www.gnu.org/licenses/agpl-3.0.html"><img alt="AGPLv3" style="border-width:0;max-height:30px;height:50%;" src="https://www.gnu.org/graphics/agplv3-155x51.png" /></a>
<a rel="license" href="https://creativecommons.org/licenses/by-nc-sa/4.0/">
   <img alt="Creative Commons License" style="border-width:0;max-height:30px;height:100%;" src="https://i.creativecommons.org/l/by-nc-sa/4.0/88x31.png" /></a>

Kanapy is distributed under the GNU Affero General Public License (AGPL) v3
[license](https://www.gnu.org/licenses/agpl-3.0.html).
Documentation and examples are distributed under the Creative Commons Attribution-NonCommercial-ShareAlike (CC BY-NC-SA 4.0) [license](https://creativecommons.org/licenses/by-nc-sa/4.0/). 

&copy; 2026 by Authors, IDEeP, Offenburg University of Applied Sciences, Germany


## Disclaimer

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

---

# Phase-masked microstructure generation extension for Kanapy (documentation phase_mask_handler)

## Workflow Overview

![Phase Mask Handler Workflow](./figs/Phasemask_workflow_graph_abstract.png)



## Abstract and Scientific Motivation

The realistic rendering of synthetic representative volume elements (RVEs) is critical for microstructure-sensitive mechanical simulations, particularly in crystal plasticity finite element methods (CPFEM). Current tools either accurately capture specific phase topologies (e.g., using spatial correlation functions) or accurately reproduce polycrystalline crystallographic texture and log-normal grain size distributions, but rarely both. 

This extension introduces a methodology scheme that couples the [**MCRpy**](https://github.com/mcrpy) tool (governing the macroscopic phase morphology via N-point statistics) with [**Kanapy**](https://github.com/ICAMS/Kanapy.git) (governing the discrete grain generation via particle packing of ellipsoids). This approach preserves highly anisotropic, banded phase structures typical of rolled metals, while maintaining mathematically rigorous crystalline features (aspect ratios and orientations). Furthermore, every phase mask provided as 3D binary array can be used to constrain the growth of ellipsoids during packing, ensuring that the generated microstructure adheres to the desired phase distribution.

---

## 1. Background and Literature Context

### 1.1 MCRpy
[MCRpy](https://github.com/mcrpy) reconstructs 3D microstructures matching 2D orthogonal slices or specific spatial correlation targets using stochastic optimization logic (e.g., Simulated Annealing). The objective function minimizes the difference between the descriptors $D_i$ (e.g., Two-Point Correlations, Lineal Path) of the generated and target structures:
$\mathcal{L} = \sum_{i=1}^{n_\mathrm{des}}\lambda_i \left\|\mathbf{D}_i^{\text{sim}} - {\mathbf{D}}^{\text{target}}_i \right\|^2$
*Outcome:* A optimized microstructure array $\mathbf{M}^\mathrm{opt}$ defining the phase state at each spatial coordinate. It excels at yielding complex, contiguous macroscopic forms (e.g., phase bands) but lacks intra-grain crystallographic sub-divisions. For detailed explanation about the MCRpy algorithm, as well as installation instructions, please refer to the [MCRpy README.md](https://github.com/NEFM-TUDresden/MCRpy/blob/main/README.md) repository and its associated documentation. For gerneral background on the mathematical basis of microstructure reconstruction, please refer to [Seibert et al., Microstructure Characterization and Reconstruction in Python: MCRpy](https://doi.org/10.1007/s40192-022-00273-4) and to [Seibert et al., Two-stage 2D-to-3D reconstruction of realistic microstructures: Implementation and numerical validation by effective properties](https://doi.org/10.1016/j.cma.2023.116098) .

### 1.2 Kanapy
Kanapy is a Python-based open-source tool for RVE generation from EBSD data [Kanapy](https://github.com/ICAMS/Kanapy/blob/master/README.md). It relies on the **Particle Packing of Ellipsoids**, placing non-overlapping geometries. 

*Limitation:* While grain geometries and crystallographic orientations are robustly mapped, phase assignments natively default to stochastic placement distributions. The presented integration bridges this gap by imposing the MCRpy topology as a constraining boundary condition upon Kanapy's particle generationn logic. Here the reader is referred to the extension of Kanapy (as modified fork [Kanapy@CMD-HSO](https://github.com/CMD-HSO/Kanapy.git) or [Kanapy Phase Mask Extension](https://doi.org/10.5281/zenodo.21820808) v6.5.-phase-mask.0 available on Zenodo) to include phase mask enforcement, which is described in detail in the following sections. The reader is also referred to the [Zandomeni, Zhao, et al., Microstructure generation of phase banded duplex steels for micromechanical modeling]()(submitted to Integrating Materials and Manufacturing Innovations, 2026) for a exemplary study of the developed methodology based on a phase-banded duplex stainless steel microstructure. For a secondary study based on the phase-banded duplex stainless steel microstructure in the context of the necessity of the 3D spatial phase distribution in the context of hydrogen embrittlement and diffusion, the reader is referred to [Zhao, Zandomeni, et al., Influence of hydrogen and microstructure on the low cycle fatigue behavior of a duplex stainless steel]()(under Review, International Journal of Fatigue, 2026)

---
## 2. Mathematical Mapping: The `PhaseMaskHandler`
This document describes the implementation that is actually present in the code base for the phase mask workflow in the standard phase mask mode. The current stable path is:

1. load and normalize the mask,
2. place particle seeds inside allowed voxels,
3. grow particles without additional mask constraints,
4. apply the mask again during voxelization.

The growth-enforcement options in the code base are still under developmentand are not part of the standard phase mask path or in the focus of this document.

### 2.1 Core Components

[`src/kanapy/utils/phase_mask_handler.py`](../src/kanapy/utils/phase_mask_handler.py)

`PhaseMaskHandler` is the central helper for reading and querying the 3D phase mask.

What it does:

- loads a `.npy` mask file or an in-memory `numpy.ndarray`,
- rescales the mask to the RVE grid with `skimage.transform.resize` when the shape differs,
- thresholds the resampled array at `0.6` and converts it to an integer mask,
- renumbers non-binary phase values to a compact phase index set starting at `0`,
- builds boolean allowed-region masks per phase,
- optionally expands the allowed region with `boundary_softness` via `scipy.ndimage.binary_dilation`.

In the current implementation the mask is treated as the geometric control for valid seeding and voxel acceptance. The handler itself is not a growth engine; it is a query layer around the mask.

The coordinate mapping is simple and discrete:

$$
i = \max\left(0, \min\left(\left\lfloor\frac{x - x_0}{\Delta x}\right\rfloor, N_x - 1\right)\right)
$$

The same clamping logic is used for `j` and `k`. This means coordinates slightly outside the box are snapped back to the border voxel instead of causing an out-of-bounds access.

Relevant methods in the standard phase mask path are:

- `is_valid_seed(x, y, z, phase)` resolves the requested phase, maps the coordinate to a voxel index, and checks the boolean phase mask at that index.
- `get_safe_voxel_coords(phase, min_distance)` uses a signed-distance field to return voxel centers whose distance to the phase boundary is at least `min_distance`.

The phase resolution is also important:

- in normal multi-phase mode, `phase` is used as provided,
- in `single_phase_mode`, phase `0` is mapped to mask phase `1` and the complementary phase is mapped to `0`.

That is why `Microstructure.init_RVE()` can override the single-phase volume fraction with the active mask fraction: the mask itself defines the occupied fraction for the single-phase case.

The file also contains helper methods such as signed-distance and projection routines. They exist in the implementation, but they are only needed by the growth branches and are not part of the standard workflow described here.

[`src/kanapy/core/api.py`](../src/kanapy/core/api.py)

`Microstructure.init_RVE()` creates the phase-mask-handler when `mask_source` is set.

The important behavior is:

- the RVE dimensions are taken from the descriptor,
- the voxel size is derived from `sideX/sideY/sideZ` and `Nx/Ny/Nz`,
- `boundary_softness` is forwarded to `PhaseMaskHandler`,
- for single-phase input, the active mask fraction overrides the phase volume fraction.

That override matters because the mask is treated as the geometric target for the actual particle population.

### 2.2 Packing Workflow

#### Particle generation

Implemented in [`src/kanapy/core/packing.py`](../src/kanapy/core/packing.py) inside `particle_generator()`.

In standard phase mask mode, particle seeding is mask-aware, but particle growth is not.

The generator does the following for each particle:

- computes the semi-axes from the statistical descriptor,
- computes a safety distance from the mask boundary as `min_value = 1.05 * max(a, b, c)`,
- asks `PhaseMaskHandler.get_safe_voxel_coords(phase, min_value)` for valid seed centers,
- picks one valid voxel center at random,
- adds a small random sub-voxel jitter to avoid all particles sitting exactly on voxel centers.

If no valid seed is found, the code gradually relaxes `min_value` and retries until a hard attempt limit is reached.

If no mask is supplied, the particle centers are sampled uniformly inside the simulation box as before.

#### Packing and growth

The standard packing path is controlled by `packingRoutine()` and `particle_grow()`.

In the standard  mode, growth is straightforward:

- the ellipsoid is scaled by the time-dependent factor,
- collisions are resolved,
- wall collisions and periodic duplicates are handled,
- the mask does not actively constrain the growing ellipsoid.

In other words: the mask is used at seed generation time, but not as a hard growth constraint in the default standard phase mask path.

### 2.3 Voxelization Workflow

#### Phase-aware voxel assignment

Implemented in [`src/kanapy/core/voxelization.py`](../src/kanapy/core/voxelization.py).

During voxelization, each ellipsoid is converted to a convex-hull-like volume and candidate voxel centers inside that volume are tested. When a phase mask is active, the code accepts a voxel only if `is_valid_seed(x, y, z, phase)` returns true for the current phase.

So the mask is enforced again at the voxel level, even though growth itself was unconstrained.

Shared voxels are then resolved with the existing overlap logic, which prefers voxels with strong node overlap and uses distance and volume as tie breakers.

#### Unassigned voxels

The current code does not leave empty voxels untouched once the initial grain-to-voxel assignment has finished. If `gr_arr` still contains zeros, `voxelizationRoutine()` enters a second recovery stage. This stage is active when one of the following is true:

- `prec_vf` is `None`,
- `prec_vf >= 1.0`,
- or a phase mask is active and `single_phase_mode` is not enabled.

This means the unassigned-voxel logic is part of the normal voxelization path for the multi-phase/masked case.

#### Step 1: Cluster detection and grain creation

The code reshapes the 1D grain array to the 3D mesh and labels connected empty regions with `scipy.ndimage.label`. Every connected component of zero-valued voxels is treated as one empty cluster.

For each cluster, the implementation performs three filters:

- minimum cluster size: clusters with fewer than 2 voxels are skipped immediately,
- size threshold: a minimum voxel count is derived from the smallest equivalent-diameter cutoff and the voxel volume,
- shape test: the voxel coordinates are used to form a covariance matrix, from which ellipsoid-like semi-axes are estimated and converted into a solidity-like score.

Only if the cluster is large enough and sufficiently compact, a new grain is created for that empty region. The new grain ID is appended to `mesh.grain_dict`, the corresponding voxels are written into `gr_arr`, and a copy of the first ellipsoid is appended to `Ellipsoids` with a phase number chosen from the cluster center.

In short: this first stage is a cluster-based hole filling step, not a direct voxel-by-voxel nearest-neighbor assignment.

#### Step 2: Mahalanobis-style voxel assignment with neighbor penalty

After the cluster stage, the remaining zeros are handled one voxel at a time. For each voxel:

- the code inspects the six direct grid neighbors and collects the grain IDs that already touch the voxel,
- the candidate ellipsoids are filtered by the phase mask via `is_valid_seed(...)`,
- for every valid candidate, a local ellipsoid distance is computed by rotating the voxel-to-center vector into ellipsoid coordinates and normalizing by the semi-axes.

That distance is the effective Mahalanobis-like metric used here:

$$
d^2 = \left(\frac{x'}{a}\right)^2 + \left(\frac{y'}{b}\right)^2 + \left(\frac{z'}{c}\right)^2
$$

where $(x', y', z')$ is the voxel offset in ellipsoid-local coordinates.

The distance is then biased by a strong neighbor penalty:

- if the candidate grain is present in the voxel's 6-neighborhood, the score is multiplied by `0.1`,
- otherwise it is multiplied by `10.0`.

The grain with the smallest penalized score wins, and the voxel is added to that grain's voxel list.

So the second stage is not a pure geometric nearest-center assignment. It is a phase-filtered ellipsoid-distance assignment that strongly prefers grains already touching the voxel.

#### Remaining voxels

After both recovery steps, any voxels still left at zero are interpreted as background or excluded matrix space:

- if a precipitate/porosity fraction is active, empty voxels become the matrix/background assignment for that case,
- if a phase mask is active, excluded voxels are assigned to the background matrix phase and grain `0`.

This is the key point for the standard phase mask workflow: the mask acts as an inclusion filter for valid grain voxels, while the recovery path tries to salvage internal empty regions first by clustering and then by penalized ellipsoid distance. Only the voxels that still remain unassigned at the end are pushed into the background assignment.

### 2.4 End-to-End Flow

```mermaid
flowchart TD
    A[Descriptor + mask_source] --> B["Microstructure.init_RVE()"]
    B --> C["PhaseMaskHandler load + resample + optional dilation"]
    C --> D["particle_generator(): safe seed voxel + jitter"]
    D --> E["particle_grow(): standard growth without mask constraint"]
    E --> F["voxelizationRoutine(): voxel candidates filtered by is_valid_seed"]
    F --> G["unassigned voxels -> connected empty clusters -> shape filter -> Mahalanobis-style neighbor penalty"]
    G --> H["remaining zeros -> background / grain 0"]
```

### 2.5 Practical Usage

The standard phase mask path is the default and is enough for the current implementation:

```python
import kanapy as knpy

ms = knpy.Microstructure(
    descriptor=phase_stats,
    name='MyRVE',
    mask_source='path/to/phase_mask.npy',
    boundary_softness=0,
)
ms.init_RVE()
ms.pack()
ms.voxelize()
```

In this setup:

- `mask_source` activates the phase mask handler,
- `boundary_softness` expands the allowed region before seeding and voxel filtering,
- `pack()` uses the standard growth behavior unless an experimental mode is explicitly requested,
- `voxelize()` performs the final mask-aware filtering and background assignment.

### 2.6 What Is Not Part Of The Standard Path

The repository contains additional mask-related helper routines for signed distances, ray marching, and center projection. They are implemented in the handler and are used by the experimental growth branches in `packing.py`, but they are not required for the standard phase mask mode that this document focuses on.

### 2.7 Summary

For the standard phase mask implementation, the phase mask does not replace Kanapy's particle packing engine. It restricts where particles may be seeded and where voxels may be assigned at the end.

So the actual behavior is:

- mask-aware seed placement,
- normal particle growth,
- mask-aware voxelization,
- background assignment for excluded voxels.
