#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Create RVE with regular paatern of rectangular cuboid grains and
predefined crystallographic texture for two phase material. 
The phase distribution can be either random or banded in y-direction.

Author: Rene, Zandomeni
IDEeP, Offenburg University of Applied Sciences, Germany

August 2026
"""
import kanapy as knpy
import numpy as np
import itertools
from kanapy.core.initializations import RVE_creator, mesh_creator
from kanapy.core.entities import Simulation_Box

# --- 1. Parameter ---
texture = 'unimodal'
matnames = ['Austenit', 'Ferrit']
vol_fractions = [0.2, 0.8]
ngr = (10, 10, 10)                    
nv_gr = (2, 2, 2)                  
dim = (ngr[0]*nv_gr[0], ngr[1]*nv_gr[1], ngr[2]*nv_gr[2])
size = (100, 100, 100)
nphases = 2
periodic = False

distribution_mode = 'random'  # Wähle: 'random' oder 'banded_y'
n_bands_total = ngr[0] * ngr[2]

# --- 2. Stats Dicts ---
stats_dict_0 = {
    'RVE': {'sideX': size[0], 'sideY': size[1], 'sideZ': size[2],
            'Nx': dim[0], 'Ny': dim[1], 'Nz': dim[2]},
    'Simulation': {'periodicity': periodic, 'output_units': 'um'},
    'Phase': {'Name': matnames[0], 'Volume fraction': vol_fractions[0]}
}
stats_dict_1 = {
    'RVE': {'sideX': size[0], 'sideY': size[1], 'sideZ': size[2],
            'Nx': dim[0], 'Ny': dim[1], 'Nz': dim[2]},
    'Simulation': {'periodicity': periodic, 'output_units': 'um'},
    'Phase': {'Name': matnames[1], 'Volume fraction': vol_fractions[1]}
}

# --- 3. Phasenaufteilung exakt berechnen ---
total_grains = np.prod(ngr)  # 343 Körner

if distribution_mode == 'random':
    n_austenit = int(round(total_grains * vol_fractions[0])) # 69
    n_ferrit = total_grains - n_austenit                     # 274
    phase_assignments = np.array([0]*n_austenit + [1]*n_ferrit)
    #np.random.seed(42)
    np.random.shuffle(phase_assignments)

elif distribution_mode == 'banded_y':
    n_bands_austenit = int(round(n_bands_total * vol_fractions[0])) # 10 Bänder
    n_bands_ferrit = n_bands_total - n_bands_austenit               # 39 Bänder
    
    bands_array = np.array([0]*n_bands_austenit + [1]*n_bands_ferrit)
    #np.random.seed(42)
    np.random.shuffle(bands_array)
    xz_phase_map = bands_array.reshape((ngr[0], ngr[2]))
    
    n_austenit = n_bands_austenit * ngr[1]  # 70 Körner
    n_ferrit = n_bands_ferrit * ngr[1]      # 273 Körner

counts = [n_austenit, n_ferrit]

# --- 4. Microstructure Objekt initialisieren ---
ms = knpy.Microstructure('from_voxels')
ms.name = "Duplex_Steel"
ms.Ngr = total_grains
ms.nphases = nphases
ms.ngrains = counts
ms.descriptor = [stats_dict_0, stats_dict_1]

ms.rve = RVE_creator(ms.descriptor, from_voxels=True)
ms.simbox = Simulation_Box(size)

ms.mesh = mesh_creator(dim)
ms.mesh.create_voxels(ms.simbox)

# --- 5. Schleife zur geometrischen Zuweisung ---
grains_raw = np.zeros(dim, dtype=int)
phases_array = np.zeros(dim, dtype=int)
grain_dict_raw = dict()
grain_phase_dict_raw = dict()

for ih in range(ngr[0]):        # X
    for ik in range(ngr[1]):    # Y (Bänder)
        for il in range(ngr[2]):# Z
            igr = il + ik*ngr[1] + ih*ngr[0]*ngr[1] + 1
            grain_dict_raw[igr] = []
            
            if distribution_mode == 'random':
                current_phase = phase_assignments[igr - 1]
            elif distribution_mode == 'banded_y':
                current_phase = xz_phase_map[ih, il]
            
            grain_phase_dict_raw[igr] = current_phase
            
            ind0 = np.arange(nv_gr[0], dtype=int) + ih*nv_gr[0]
            ind1 = np.arange(nv_gr[1], dtype=int) + ik*nv_gr[1]
            ind2 = np.arange(nv_gr[2], dtype=int) + il*nv_gr[2]
            
            listOLists = [ind0, ind1, ind2]
            ind_list = itertools.product(*listOLists)
            
            for ind in ind_list:
                nv = np.ravel_multi_index(ind, dim, order='F')
                grain_dict_raw[igr].append(nv + 1)
                
            grains_raw[ind0[0]:ind0[-1]+1,
                       ind1[0]:ind1[-1]+1,
                       ind2[0]:ind2[-1]+1] = igr
                   
            phases_array[ind0[0]:ind0[-1]+1,
                         ind1[0]:ind1[-1]+1,
                         ind2[0]:ind2[-1]+1] = current_phase

# --- 6. Korn-IDs nach Phasen sortieren (Kanapy-Konformität herstellen) ---
p0_gids = [g for g, p in grain_phase_dict_raw.items() if p == 0]
p1_gids = [g for g, p in grain_phase_dict_raw.items() if p == 1]
sorted_old_gids = p0_gids + p1_gids  # Alle Phase 0 Körner zuerst, dann Phase 1

# Mapping alte ID -> neue fortlaufende ID (1 bis 343)
mapping = {old_gid: new_gid for new_gid, old_gid in enumerate(sorted_old_gids, start=1)}

# 3D Grains-Array re-nummerieren
grains_renumbered = np.zeros_like(grains_raw)
for old_gid, new_gid in mapping.items():
    grains_renumbered[grains_raw == old_gid] = new_gid

# Dictionaries re-nummerieren
grain_dict = {mapping[gid]: voxels for gid, voxels in grain_dict_raw.items()}
grain_phase_dict = {mapping[gid]: phase for gid, phase in grain_phase_dict_raw.items()}

# --- 7. Werte an Mesh-Objekt übergeben ---
ms.mesh.grains = grains_renumbered
ms.mesh.phases = phases_array
ms.mesh.grain_dict = grain_dict
ms.mesh.grain_phase_dict = grain_phase_dict
ms.mesh.ngrains_phase = counts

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
# --- 8. Orientierungen erzeugen & Export ---
ms.generate_orientations('random', ang=[0, 45, 0], omega=7.5)

ms.plot_voxels()
ms.plot_voxels(phases=True)
ms.write_HSO_files(nodes='v', ialloy=[1, 2], path='./Test')