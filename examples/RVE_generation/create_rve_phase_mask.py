"""
Create an RVE based on statistical information of a microstructure.

Author: Rene Zandomeni
IDEEP, University of Applied Sciences Offenburg, Germany
July 2026
"""

import kanapy as knpy
from math import pi
from orix.quaternion import Orientation
import numpy as np
texture = 'unimodal'  # chose texture type 'random' or 'unimodal'
matname = 'Simulanium'  # Material name

# load phase mask
vf0 = 0.40  # volume fraction of phase 1
vf1 = 0.60  # volume fraction of phase 2
periodic = False
name0 = 'Austenite'
name1 = 'Ferrite'
nvox = 64  # number of voxels in each Cartesian direction (cuboid RVE)
lside = 86  # side length in micron in each Cartesian direction

ms_stats_0 = {  # statistical data for dense phase
    "Grain type": "Elongated",
    "Equivalent diameter": {
        "sig": 1.0, "scale": 5.0, "cutoff_min": 5.0, "cutoff_max": 20.0},
    "Aspect ratio": {
        "sig": 0.7, "scale": 1.0, "cutoff_min": 0.6, "cutoff_max": 1.8},
    "Tilt angle": {
        "kappa": 1.0, "loc": 0.5*pi, "cutoff_min": 0.0, "cutoff_max": pi},
    "RVE": {
        "sideX": lside, "sideY": lside, "sideZ": lside,
        "Nx": nvox, "Ny": nvox, "Nz": nvox},
    "Simulation": {
        "periodicity": periodic, "output_units": "mm"},
    "Phase": {
        "Name": name0, "Number": 0, "Volume fraction": vf0}
}

ms_stats_1 = {  # statistical data for porosity (will not be considered explicitly)
    "Grain type": "Elongated",
    "Equivalent diameter": {
        "sig": 0.8, "scale": 5.0, "cutoff_min": 5.0, "cutoff_max": 20.0},
    "Aspect ratio": {
        "sig": 0.8, "scale": 3.5, "cutoff_min": 1.5, "cutoff_max": 4.5},
    "Tilt angle": {
        "kappa": 1.5, "loc": 0.5*pi, "cutoff_min": 0.0, "cutoff_max": pi},
    "RVE": {
        "sideX": lside, "sideY": lside, "sideZ": lside,
        "Nx": nvox, "Ny": nvox, "Nz": nvox},
    "Simulation": {
        "periodicity": periodic, "output_units": "mm"},
    "Phase": {
        "Name": name1, "Number": 1, "Volume fraction": vf1}
}


# create and visualize synthetic RVE
# create kanapy microstructure object
ms = knpy.Microstructure(descriptor=[ms_stats_0, ms_stats_1], 
                         name=matname + '_' + texture + '_texture', 
                         mask_source=r'..\phasemask\duplex_phase_mask.npy')
ms.init_RVE()  # initialize RVE including particle distribution
ms.pack(mask_enforcement_mode='legacy', save_files=True)  # perform particle simulation to distribute grain nuclei in RVE volume
ms.voxelize()  # create structured mesh and assign voxels to grains according to particles
def renumber_grain_ids(grain_elements, grain_orient, grain_phase=None, grain_dict=None):
    old_ids = sorted(grain_elements.keys())
    mapping = {old_gid: new_gid for new_gid, old_gid in enumerate(old_ids, start=1)}
    new_grain_elements = {mapping[gid]: eids for gid, eids in grain_elements.items()}
    new_grain_orient = {mapping[gid]: ori for gid, ori in grain_orient.items()} if grain_orient is not None else None
    new_grain = {mapping[gid]: elems for gid, elems in grain_dict.items()} if grain_dict is not None else None
    if grain_phase is not None:
        new_grain_phase = {mapping[gid]: phase for gid, phase in grain_phase.items()}
    else:
        new_grain_phase = None
    return new_grain_elements, new_grain_orient, new_grain_phase, new_grain, mapping
ms.mesh.voxel_dict,ms.mesh.grain_ori_dict,ms.mesh.grain_phase_dict,ms.mesh.grain_dict, mapping = renumber_grain_ids(ms.mesh.voxel_dict, ms.mesh.grain_ori_dict, ms.mesh.grain_phase_dict,ms.mesh.grain_dict)
sorted_grains = sorted(
    ms.mesh.grain_dict.keys(),
    key=lambda g: ms.mesh.grain_phase_dict[g]
)
ms.mesh.grain_dict = {
    gid: ms.mesh.grain_dict[gid]
    for gid in sorted_grains
}
# optional (empfohlen!): gleiche Reihenfolge auch für andere Dicts
ms.mesh.grain_phase_dict = {
    gid: ms.mesh.grain_phase_dict[gid]
    for gid in sorted_grains
}
ms.generate_orientations('random', ang=[0, 45, 0], omega=7.5)
ms.write_HSO_files(nodes='v', ialloy=[1,2],path='./Test') 
ms.plot_voxels(sliced=True)  # plot voxels colored according to grain number
ms.plot_voxels(phases=True)
ms.generate_orientations('random', ang=[0, 45, 0], omega=7.5)
print('Plotting grain colors according to IPF key.')
ms.plot_voxels(ori=True, sliced=False)
# output rve in voxel format
ms.write_voxels(file=f'{matname}_voxels.json', script_name=__file__, mesh=False, system=False)