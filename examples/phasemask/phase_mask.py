# -*- coding: utf-8 -*-
'''
    This script is an example of how to use the Kanapy Phase Mask Extension to generate a two-phase duplex steel microstructure 
    with a prescribed phase distribution using a phase mask array. The example demonstrates the generation of a microstructure 
    based on EBSD data and the creation of an RVE with the specified phase distribution. Note that if no EBSD data is provided,
    the script will generate a random microstructure with the specified phase distribution.

    Authors: Rene Zandomeni
    IDEeP, Offenburg University of Applied Sciences, Germany
'''
# import standard libraries
import kanapy as knpy
print(f"Using kanapy version: {knpy.__version__}")
import numpy as np
from math import pi
import os
import matplotlib.pyplot as plt
#######################################################################################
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
def save_figures(figs, base_path, prefix):
    if isinstance(figs, plt.Figure):
        figs = [figs]
    elif isinstance(figs, (list, tuple)):
        flat = []
        for f in figs:
            if isinstance(f, (list, tuple)):
                flat.extend(f)
            else:
                flat.append(f)
        figs = flat
    else:
        figs = [figs]
    for i, fig in enumerate(figs):
        if isinstance(fig, plt.Figure):
            if hasattr(fig, "axes") and len(fig.axes) > 1:
                for j, ax in enumerate(fig.axes):
                    ax.figure.savefig(
                        os.path.join(base_path, f"{prefix}_{i}_subplot_{j}.png"),
                        dpi=600,
                        bbox_inches="tight"
                    )
                    plt.close(ax.figure)
            else:
                fig.savefig(
                    os.path.join(base_path, f"{prefix}_{i}.png"),
                    dpi=600,
                    bbox_inches="tight"
                )
                plt.close(fig)
        else:
            print(f"Skipping invalid object: {type(fig)} -> {fig}")
#######################################################################################
# Define RVE parameters
#######################################################################################
microstructure_key = '1150' # Choose the microstructure key for the heat treatment, e.g., '1050', '1150', or '1250'
abq_key = f"{microstructure_key}_abq"

phase_mask_path = f"./examples/phasemask/{microstructure_key}_duplex_phase_mask.npy" # path to the phase mask array
# for a minimal working example, you can use the smaller phase mask array provided "1150_duplex_phase_mask_small.npy" in the examples/phasemask folder.
phase_mask_path = f"./examples/phasemask/{microstructure_key}_duplex_phase_mask_small.npy" # path to the phase mask array

outpath = f"./examples/phasemask/res_phasemask/" # path to the output folder for figures and data files
os.makedirs(outpath, exist_ok=True) # create the output folder if it does not exist

ebsd_path = f"./your_ebsd_data.ctf" # path to the EBSD data file
ebsd_path = r"D:\02_FatDplxH2\09_DataFusion_StrainPart\EBSD\1150\1150_CS_raw.ctf"
ms_deq_list = [[3,30],[3,30]] # min max cut off for the equivalent diameter of the grains in microns for each phase

if 'small' in phase_mask_path:
    Nv = 64 # number of voxels in each Cartesian direction (cuboid RVE)
    RVE_size = 86 # size of the RVE in microns
else:
    Nv = 128 # number of voxels in each Cartesian direction (cuboid RVE)
    RVE_size = 172 # size of the RVE in microns

matname0 = 'fcc' # name of phase 0
matname1 = 'bcc' # name of phase 1

# Note the volume fraction will be overwritten by the phase mask array if it is provided
#######################################################################################
# Start with the analysis of the EBSD data and generation of the microstructure statistics
#######################################################################################
ebsd = None
ms_stats_list = []
if ebsd_path is not None and os.path.exists(ebsd_path):
    print(f"EBSD data file found at {ebsd_path}. Proceeding with EBSD data analysis...")
    ebsd = knpy.EBSDmap(ebsd_path, max_angle=10, gs_min=40, show_plot=False,show_hist=False)
    for i in range(len(ebsd.ms_data)):
        ms_data = ebsd.ms_data[i]
        matname = ms_data['name'].lower().replace(' ', '_')  # material name = MTEX Phase name (lower case and w/o blanks)
        print(f'Material name: {matname}')
        gs_param = ms_data['gs_param']  # parameters for lognorm distr of grain size: [std dev., location, scale]
        print(f'Grain size parameters: {gs_param}')
        ar_param = ms_data['ar_param']  # parameters for lognorm distr. of aspect ratios [std dev., location, scale]
        print(f'Aspect ratio parameters: {ar_param}')
        om_param = ms_data['om_param']  # parameters for normal distribution of ellipsoid tilt angles [std dev., mean]
        print(f'Tilt angle parameters: {om_param}')
        vf_param = ms_data['vf']        # parameter for volumefraction 
        print(f'Volume fraction: {vf_param}')
        phnum_param = i+1
        ms_stats = knpy.set_stats(gs_param, ar_param, om_param,
                                deq_min=ms_deq_list[i][0], deq_max=ms_deq_list[i][1], asp_min=0.95, asp_max=3.5,
                                omega_min=0.0, omega_max=np.pi, voxels=Nv, size=RVE_size,
                                VF=vf_param, phasename=matname, phasenum=phnum_param)
        print('*** Statistical microstructure descriptors ***')
        ms_stats_list.append(ms_stats)
        print(ms_stats_list[i])
else:
    print(f"EBSD data file not found at {ebsd_path}. Proceeding without EBSD data.")
    print("Use the following default statistical microstructure descriptors for the two phases:")
    ms_stats_0 = {
        'Grain type': 'Elongated', 
        'Equivalent diameter': {
            'sig': 0.8941770228108916, 'loc': 0.0, 'scale': 9.231311013888327, 'cutoff_min': ms_deq_list[0][0], 'cutoff_max': ms_deq_list[0][1]}, 
        'RVE': {
            'sideX': RVE_size, 'sideY': RVE_size, 'sideZ': RVE_size, 'Nx': Nv, 'Ny': Nv, 'Nz': Nv}, 
        'Simulation': {
            'periodicity': True, 'output_units': 'um'}, 
        'Phase': {
            'Name': matname0, 'Number': 1, 'Volume fraction': 0.395}, 
        'Aspect ratio': {
            'sig': 0.5029610853617353, 'loc': 0.0, 'scale': 2.025062412319332, 'cutoff_min': 0.95, 'cutoff_max': 3.5}, 
        'Tilt angle': {
            'kappa': 0.9682975990883456, 'loc': 0.47943967902635265, 'cutoff_min': 0.0, 'cutoff_max': pi}}

    ms_stats_1 = {
        'Grain type': 'Elongated', 
        'Equivalent diameter': {
            'sig': 1.2230031860749704, 'loc': 0.0, 'scale': 14.033916214993225, 'cutoff_min': ms_deq_list[1][0], 'cutoff_max': ms_deq_list[1][1]}, 
        'RVE': {
            'sideX': RVE_size, 'sideY': RVE_size, 'sideZ': RVE_size, 'Nx': Nv, 'Ny': Nv, 'Nz': Nv}, 
        'Simulation': {
            'periodicity': True, 'output_units': 'um'}, 
        'Phase': {
            'Name': matname1, 'Number': 2, 'Volume fraction': 0.605}, 
        'Aspect ratio': {
            'sig': 0.5120451432898872, 'loc':0.0, 'scale': 2.1194967107501403, 'cutoff_min': 0.95, 'cutoff_max': 3.5}, 
        'Tilt angle': {
            'kappa': 1.6111352005302326, 'loc': 0.2730402097831992, 'cutoff_min': 0.0, 'cutoff_max': pi}}
    print('*** Statistical microstructure descriptors ***')
    ms_stats_list.append(ms_stats_0)
    print(f'*** Statistical microstructure descriptors for phase 0 {matname0} ***')
    print(ms_stats_list[0])
    ms_stats_list.append(ms_stats_1)
    print(f'*** Statistical microstructure descriptors for phase 1 {matname1} ***')
    print(ms_stats_list[1])
print('Finished microstructure analysis, now generating RVEs with mcrpy and kanapy...')
#########################################################################################################################
# Start with microstructure reconstruction, particle packing and voixelization with phase mask
#########################################################################################################################
print(f'Generating RVE with phase mask...')
print(f"Loading microstructure phase mask from: {phase_mask_path}")
phase_mask = np.load(phase_mask_path) # load the phase mask array
print(f"Processing microstructure with shape {phase_mask.shape} and phases {np.unique(phase_mask)}")
# create from each mcrpy rve with 128 voxels, 5 smaller rves with 64 voxels
# create arary with start and en indizes in x,y,z first 8 crops is 1/8 of the RVE and the 5th is the center of the RVE
ms = knpy.Microstructure(descriptor=ms_stats_list, name='RVE_phasemask',
                            mask_source=phase_mask,boundary_softness=1)
ms.init_RVE() # Initialize the RVE with the phase mask, which will constrain the particle seeding and voxel assignment
ms.pack() # Perform the particle packing with the phase mask constraints
fig = ms.plot_ellipsoids(phases=True)
fig = ms.plot_ellipsoids()
ms.voxelize(dim=(Nv, Nv, Nv)) # Voxelize the microstructure with the phase mask constraints
fig = ms.plot_voxels(sliced=False,silent=True)
save_figures(fig, outpath, f'RVE_kanapy')
fig = ms.plot_voxels(sliced=True,silent=True)
save_figures(fig, outpath, f'RVE_kanapy_sliced')
fig = ms.plot_voxels(phases=True,sliced=False,silent=True)
save_figures(fig, outpath, f'RVE_kanapy_phases')
fig = ms.plot_voxels(phases=True,sliced=True,silent=True)
save_figures(fig, outpath, f'RVE_kanapy_phases_sliced')
#########################################################################################################################
# renumbering grain ids  starting at 1 continuously for abaqus output 
#########################################################################################################################
ms.mesh.voxel_dict,ms.mesh.grain_ori_dict,ms.mesh.grain_phase_dict,ms.mesh.grain_dict, mapping = renumber_grain_ids(ms.mesh.voxel_dict, ms.mesh.grain_ori_dict, ms.mesh.grain_phase_dict,ms.mesh.grain_dict)
sorted_grains = sorted(
    ms.mesh.grain_dict.keys(),
    key=lambda g: ms.mesh.grain_phase_dict[g]
)
ms.mesh.grain_dict = {
    gid: ms.mesh.grain_dict[gid]
    for gid in sorted_grains
}
ms.mesh.grain_phase_dict = {
    gid: ms.mesh.grain_phase_dict[gid]
    for gid in sorted_grains
}
fig = ms.plot_stats(silent=True)
save_figures(fig, outpath, f'RVE_kanapy_stats')
if ebsd is not None: 
    fig = ms.plot_stats_init(gs_data=[ebsd.ms_data[0]['gs_data'],ebsd.ms_data[1]['gs_data']], ar_data=[ebsd.ms_data[0]['ar_data'],ebsd.ms_data[1]['ar_data']], silent=True)
    save_figures(fig, outpath, f'RVE_kanapy_stats_init')
    fig = ms.plot_stats_init(show_res=True,gs_data=[ebsd.ms_data[0]['gs_data'],ebsd.ms_data[1]['gs_data']], ar_data=[ebsd.ms_data[0]['ar_data'],ebsd.ms_data[1]['ar_data']],silent=True)
    save_figures(fig, outpath, f'RVE_kanapy_stats_init_res')
print(f"Finished generating RVE with phase mask, now generating orientations...")
if ebsd is not None:
    print("EBSD data provided, generating orientations based on EBSD data for the microstructure.")
    ms.generate_orientations(ebsd)
else:
    print("No EBSD data provided, generating random orientations for the microstructure.")
    ms.generate_orientations('random')
print(f"Finished generating orientations, now writing output files...")
#########################################################################################################################
# Export data files
#########################################################################################################################
print(f"Writing output files to {outpath}...")
print(f"Writing voxel data and microstructure statistics to {microstructure_key}.json...")
ms.write_voxels(file=microstructure_key+'.json',path=outpath) # json file with voxel data and microstructure statistics
print(f"Writing input files for Abaqus...")
ms.write_HSO_files(nodes='v', ialloy=[1,2], path=outpath) # write out abauqs input files
if ebsd is not None: # if ebsd data is provided write out new data file format see: DOI:10.1002/adem.202401876
    print(f"Writing new data file format of kanapy, user terminal input needed...")
    ms.write_data() # new data file format of kanapy
